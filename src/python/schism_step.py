import python.cuda_functions as cufunc
import iop.readSflux as readSflux
import iop.writeOutput as writeOutput
import cupy as cp
import numpy as np
import debug.monitor as monitor
from cupyx.scipy.sparse.linalg import cg, gmres, minres, LinearOperator

# from solver.pcg_solver import PCGSolver
from python.schism_consts import VISTA, DEBUG
# from cupy import cudaMemcpyFromSymbol




import time

_starts = {}
_times = {}
def tic(name):
    cp.cuda.Device().synchronize()
    _starts[name] = time.perf_counter()
def toc(name):
    cp.cuda.Device().synchronize()
    _times[name] = _times.get(name, 0.0) + (time.perf_counter() - _starts[name])



def solveWaveEquation(solver, maxIter=1000, tol=1e-12, ): 
    """
    Solve wave equation using Conjugate Gradient method.
    Assumes all arrays are already stored in Node as doubles.

    NOTATION: rMr and similar variable names stand for the dot product (r^T)Mr.
    """
    global N, NN


    time1 = time.time()
  
    its = solver.solve(rtol=tol, maxiter=maxIter)
    solver.checkSolution() # XXXXXXXX

    time2 = time.time()
    print(f"Time to setup and solve: {time2 - time1:.3f} , iterations: {its}")

    return its

    



def computeMeteorologicalForcing(opt, time, sflux):
    # Convert simulation time (seconds from start) to Julian day using namelist start and sflux's JD convention
    if opt.nws == 0:
        return

    jd_midnight = sflux.dataset1.julianDay(opt.start_year, opt.start_month, opt.start_day)
    julian_day = jd_midnight + opt.start_hour / 24.0 + time / 86400.0 + opt.utc_start/24.0

    u_air_node, v_air_node, p_air_node, t_air_node, q_air_node = sflux.getWinds(julian_day)

    cufunc.setWinds(u_air_node, v_air_node, p_air_node)

    print("WARNING: Sflux reading is not well optimized yet. I believe it does unnecesary computations every time step")  # XXXXXXXX


minDtOut = {}
minDtPin = {}
minDtHost = {}
transportLoop = None
transportLoopModule = None
subcycleCounts = []  # horizontal transport substeps, one entry per step

def loadTransportLoop():
    # Build transport_loop.cpp with g++ the first time, and again when the source is newer.
    global transportLoopModule
    if transportLoopModule is not None:
        return transportLoopModule

    import os
    import importlib.util
    import subprocess
    import sysconfig
    import pybind11

    here = os.path.dirname(os.path.abspath(__file__))
    src = os.path.join(here, "transport_loop.cpp")
    buildDir = os.path.join(here, "build_transport_loop")
    out = os.path.join(buildDir, "transport_loop" + sysconfig.get_config_var("EXT_SUFFIX"))

    if not os.path.exists(out) or os.path.getmtime(out) < os.path.getmtime(src):
        os.makedirs(buildDir, exist_ok=True)
        cudaHome = os.environ.get("CUDA_HOME") or os.environ.get("TACC_CUDA_DIR")
        if not cudaHome:
            raise RuntimeError("CUDA_HOME (or TACC_CUDA_DIR) is not set")

        inc = [pybind11.get_include(), sysconfig.get_paths()["include"],
               os.path.join(cudaHome, "include")]
        libdirs = [os.path.join(cudaHome, "lib64"),
                   os.path.join(cudaHome, "lib64", "stubs")]
        rpaths = [os.path.join(cudaHome, "lib64")]
        inc = [d for d in inc if os.path.isdir(d)]
        libdirs = [d for d in libdirs if os.path.isdir(d)]

        tmp = f"{out}.tmp{os.getpid()}"
        cmd = ([os.environ.get("CXX", "g++"), "-O3", "-std=c++17", "-shared", "-fPIC", src, "-o", tmp]
               + [f"-I{d}" for d in inc] + [f"-L{d}" for d in libdirs]
               + [f"-Wl,-rpath,{d}" for d in rpaths] + ["-lcuda"])
        print("building transport_loop:\n  " + " ".join(cmd), flush=True)
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError("building transport_loop.cpp failed:\n" + res.stderr[-4000:])
        os.replace(tmp, out)

    spec = importlib.util.spec_from_file_location("transport_loop", out)
    transportLoopModule = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(transportLoopModule)
    return transportLoopModule

def initTransportLoop():
    # Kernel handles are the CuPy functions already compiled for each GPU.
    global transportLoop
    if transportLoop is not None:
        return

    import iop.cudaKernelWrapper as ckw
    mod = loadTransportLoop()
    transportLoop = mod.TransportLoop()
    tpb = ckw.THREADS_PER_BLOCK
    for device_id in ckw.configCuda.devices:
        with cp.cuda.Device(device_id):
            # kernel_func is a CuPy RawKernel. The CUfunction handle is kernel.ptr,
            # and it is the handle for the device that is current here.
            kernels = {
                "horizontalAdvectionPrepare": int(cufunc.horizontalAdvectionPrepare.kernel_func.kernel.ptr),
                "minTransportDt": int(cufunc.minTransportDtKernel.kernel_func.kernel.ptr),
                "horizontalAdvectionUpdate": int(cufunc.horizontalAdvectionUpdate.kernel_func.kernel.ptr),
                "finishTransportSubcycle": int(cufunc.finishTransportSubcycle.kernel_func.kernel.ptr),
            }
            transportLoop.addDevice(device_id, tpb, kernels)

def minTransportDt():
    # Buffers are allocated once. The host buffer is pinned, so the reset and the
    # copy of the one minimum do not allocate and do not go through a pageable copy.
    # The kernel reduces with atomicMin, so out must be reset to 1e34 before each launch.
    vals = []
    import iop.cudaKernelWrapper as ckw
    for device_id in ckw.configCuda.devices:
        with cp.cuda.Device(device_id):
            if device_id not in minDtOut:
                minDtOut[device_id] = cp.empty(1, dtype=cp.float64)
                minDtPin[device_id] = cp.cuda.alloc_pinned_memory(8)
                minDtHost[device_id] = np.frombuffer(minDtPin[device_id], dtype=np.float64, count=1)
            out = minDtOut[device_id]
            host = minDtHost[device_id]
            host[0] = 1e34
            out.set(host)
            cufunc.minTransportDtKernel(out)  # elements, onlycurrent
            out.get(out=host)
            vals.append(float(host[0]))
    return min(vals)

def totalTracerMass():
    # Sum over wet resident elements of vol*tr_el
    import iop.cudaKernelWrapper as ckw
    ntr = writeOutput.ntracersOut
    masses = np.zeros(ntr, dtype=np.float64)
    for device_id in ckw.configCuda.devices:
        with cp.cuda.Device(device_id):
            out = cp.zeros(ntr, dtype=cp.float64)
            cufunc.computeTotalTracerMass(out)
            masses += out.get()
    return masses

def computeTransport(dt: float):

    cufunc.computeHorizAdvecFluxes()
    cufunc.storeTransportStep()

    initTransportLoop()
    subcycleCounts.append(transportLoop.run(dt))

    cufunc.verticalAdvectionUpdate(dt)
    cufunc.verticalDiffusionUpdate(dt)
    # Update the tracers at the nodes from the elements
    cufunc.nodalTracerUpdate()

def schism_step(it: int, namelist, bctides, sflux, solver):

    core = namelist.core
    opt  = namelist.opt

    

    # SAL option: scale gravity
    cufunc.scaleGravity(opt.loadtide_coef)

    dt = core.dt

    time = it*dt

    # Broadcast to global module (XXX I think this is not needed)
    # time_stamp=time; it_main=it

    
    # Compute time ramps for boundary elevation forcing, wind and pressure forcing and tidal potential forcing
    cufunc.computeTimeRamps(time, opt.nws, opt.if_source, opt.drampbc, opt.drampwind, opt.drampwafo, opt.dramp_ss, opt.dramp)
    
    print(f"time = {time}, it = {it}")


    #  Compute new bed deformation
    cufunc.computeBedDeformation()


    # Earth tidal potential and loading tide at nodes: pre-compute to save time
    cufunc.computeTidalPotential(time, bctides.tfreq, bctides.tamp, bctides.tnf, 
                                 bctides.tear, bctides.jspc)


    tic("computeMeteorologicalForcing")
    computeMeteorologicalForcing(opt, time, sflux)  # Lines 458-1014
    toc("computeMeteorologicalForcing")


    # computeTracerStuff()            # Lines 1015-1145

    
    # # Compute hydraulic transfer blocks together with reading in flux values
    # computeHydraulicTransfer()      # Lines 1146-1330


    # Get boundary conditions from external files
    cufunc.getBoundaryConditions(time)          # Lines 1331-1584


    # # Read in volume/mass sources/sinks
    # readInSourcesSinks()              # Lines 1585-1610


    # # Calculation of cross-section areas and length for flow b.c.
    # computeFlowBcAreas()                   # Lines 1611-1758

    # Computes the cross-section areas and lengths for flow boundary conditions at each segment.
    cufunc.resetBoundaryAreas()
    cufunc.computeBoundaryAreas()


    # XXX I think I will combine all BCs into one function
    # Compute new vel. for flow b.c. (uth,vth)
    cufunc.computeFlowBcVelocities(time)            # Lines 1759-1800



    # Bottom drag coefficients for nchi=-1 or 1; Cd and Cdp for nchi=0 already read in
    ####cufunc.computeBottomDrag()                  # Lines 1801-1961


    # bypass solver for transport only XXXX
    # I haven't included this in the code yet


    # bottom drag and vegetation drag
    cufunc.computeBottomDragVegetation()      # Lines 2353-2662



    cufunc.computeTurbulence()                # Lines 2663-3839


    # Horizontal viscosity, implemented as a filter (also Shapiro filter)
    cufunc.computeHorizontalViscosity()       # Lines 3840-4160


    # Backtracking/upwind for momentum
    tic("backtrackAllNodes")
    try:
        monitor.debugPlotIdx[0] = 0   
             
        cufunc.backtrackAllNodes()              # Lines 4161-5029

        # if it >= 0 and not VISTA:
        #     import debug.newmonitor as newmonitor
        #     newmonitor.show()

        # if it >= 0:
        #     monitor.plotMesh()        

        cp.cuda.Device().synchronize() # XXXX needed? There are other synchronize calls inside backtrackAllNodes
        # if it >= 69:
        #     res = monitor.plotMesh()
        #     if not res:
        #         raise ValueError("Mesh is not valid")
    except Exception as e:
        print(f"Error in backtrackAllNodes: {e}")
    toc("backtrackAllNodes")
    print(_times)

    # Vertical advection 
    if opt.iupwind_mom != 0:
        raise ValueError("iupwind_mom != 0 is not implemented yet")
    # computeVerticalAdvection()        # Lines 5030-5122

    # if it >= 0:
    #     monitor.fortranDebugPlot(it)

    cufunc.computeElevationBoundaryConditions(time)


    cufunc.computeVerticallyIntegratedVelocity()       # Lines 5122-5320


    # compute vegetation and drag model parameters
    cufunc.computeVegetationAndDragParameters()


    # Density gradient at element centers (splines first, then reconstruction)
    cufunc.computeDensityCubicSplines()
    cufunc.computeDensityGradient()


    cufunc.computeBaroclinicTerm()


    # Elem. average ghat1 (in eframe if ics=2; \breve{G} in notes). Dimension: m^2/s
    cufunc.computeElemAverageGhat()                 # Lines 5533-5783


    # setup coefficient matrix, sparsem, for the wave equation
    #!...  No elevation essential b.c. are imposed yet but other b.c. is imposed
    cufunc.setupCoefficientMatrixAndRHS(time)       # Lines 5826-


    cufunc.rollUpElevation()


    cufunc.setEssentialBC()


    #  Solve the wave equation
    # cufunc.printMatrix(True)   
    its = solveWaveEquation(solver, maxIter = opt.mxitn0, tol = 1e-6*opt.rtol0)


    # cufunc.printMatrix(True)   
    # if it >= 2:
    #     N = 592
    #     A = cp.zeros((N, N))
    #     cufunc.returnMatrix(A)
    #     # Create array snz with the nonzero, non-diagonal elements of res
    #     # Extract the diagonal
    #     diagonal = cp.diag(A)
    #     # Create array with zeros on diagonal
    #     A_no_diag = A.copy()
    #     cp.fill_diagonal(A_no_diag, 0)

    #     # Count non-zeros per row (excluding diagonal)
    #     nnz_per_row = cp.sum(A_no_diag != 0, axis=1)

    #     # Extract non-zero, non-diagonal elements
    #     snz = A_no_diag[A_no_diag != 0]      

    #     X = cp.zeros(N)
    #     cufunc.returnX(X)

    #     B = cp.zeros(N)
    #     cufunc.returnB(B)    

    cufunc.updateElevation()


    # Momentum equations	
     
    # Precompute elevation gradient, atmo. pressure and earth tidal potential 
    cufunc.computeHorGradientAtSide()  # lines -7296


    cufunc.solveMomentumEquations(time)
    

    cufunc.applyMomentumBC()

    if opt.ishapiro == 1:
        # The Shapiro filter is applied in two steps
        cufunc.shapiroFilter1()
        cufunc.shapiroFilter2()

    cufunc.computeVerticalVelocity()

    # Transport    lines 7388-8111
    computeTransport(dt)




    # cufunc.updateBedDeformation()  // XXXX CHECK IF updateZCoordData MUST BE CALLED HERE



    cufunc.ul0UpdateZCoords()
    
    cufunc.ul0ComputeDryElements()

    cufunc.ul0ComputeDryNodes()

    cufunc.ul0UpdateRewettedNodes(it, 0)  # iths XXXXXXX
    
    cufunc.ul0UpdateSides(it, 0)  # iths XXXXXXXX

    cufunc.ul0UpdateSides2()  # iths XXXXXXXX

    # Density
    cufunc.computeNodeDensity()
    cufunc.computeElemDensity()

    # total_TR.out (Fortran after level update: time/86400, domain tracer masses)
    if DEBUG:
        writeOutput.writeTotalTR(time, totalTracerMass())

    # Adjust mass after level change
    # XXXXXXXXX IMPLEMENT THIS


    # Compute nodal velocities from side velocities
    cufunc.zeroNodalVelocities()
    cufunc.computeNodalVerticalVelocities1()
    cufunc.computeNodalVerticalVelocities2()
    cufunc.computeNodalHorizontalVelocities1()
    cufunc.computeNodalHorizontalVelocities2()
    pass
    cufunc.resetVelocityOpenBndNodes()
    cufunc.setVelocityOpenBndNodes()



    # var = monitor.getElementVar("z", 0)
    # syncrhonize 


    # var = monitor.getNodeVar("eta")
    # eta[:, it] = var
    # cufunc.getElementVar(monitor.varCodeDict["x"], var, 0) # monitor.varCodeDict["x"]


    # Update bed deformation and depth info  lines 8156-
 

    # Optional calculations


    




    
