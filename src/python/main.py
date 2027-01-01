# import faulthandler, sys
# faulthandler.dump_traceback(file=sys.stderr)                     # one trace at startup: confirms output arrives
# faulthandler.dump_traceback_later(60, repeat=True, file=sys.stderr)

import os
import glob
import importlib.util
from setuptools import setup, Extension
from setuptools.command.build_ext import build_ext
import sys
import cupy as cp
import debug.monitor as monitor
import time
import pybind11
from solver.pcg_solver import PCGSolver, PCGSolverMultiGPU
from python.schism_consts import VISTA, WINDOWS
from iop.writeOutput import writeOutput, initializeOutput, getOutputTime
import iop.cudaKernelWrapper as ckw
from iop.deviceToHost import DeviceToHost


pool = cp.cuda.MemoryPool()
cp.cuda.set_allocator(pool.malloc)

# For profiling
from line_profiler import LineProfiler





# Enable verbose output
os.environ['DISTUTILS_DEBUG'] = '1'
os.environ['VERBOSE'] = '1'


# # Print diagnostic information
# print("Python version:", sys.version)
# print("Include paths:")
# for path in [
#     r'C:\Users\jmgonzalez\AppData\Local\miniconda3\envs\gschism\Lib\site-packages\pybind11\include',
#     r'C:\Users\jmgonzalez\apps\vcpkg\installed\x64-windows\include',
#     'src/include'
# ]:
#     print(f"  {path} exists: {os.path.exists(path)}")


import numpy as np
import timeit

import matplotlib
# matplotlib.use('TkAgg') 
from matplotlib import pyplot as plt
from matplotlib.collections import LineCollection




sys.path.append(os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(__file__))), 'src'))

from iop.cudamodule import CudaSourceManager
from iop.processConstantsHeader import processConstants
from python.schism_init import readNamelist, schism_init
from python.schism_step import schism_step, solveWaveEquation, computeMeteorologicalForcing, computeTransport
from python.schism_consts import *
import python.cuda_functions as cufunc
import argparse


# import src.io.readSflux as readSflux
from iop.readSflux import SFlux


def compile_and_import(module_name, cpp_file):
    """Compile and import a C++ module dynamically."""

    cpp_file = os.path.abspath(cpp_file)
    
    # Ensure the C++ file exists
    if not os.path.exists(cpp_file):
        raise FileNotFoundError(f"C++ source file '{cpp_file}' does not exist.")

    # Build directory for intermediate files
    build_dir = os.path.abspath("build")
    os.makedirs(build_dir, exist_ok=True)

    # Output file name with platform-specific suffix
    output_files = glob.glob(f"{module_name}*.so")
    output_file = output_files[0] if output_files else f"{module_name}.so"

    # Check caching: Rebuild only if necessary
    if os.path.exists(output_file) and os.path.getmtime(output_file) >= os.path.getmtime(cpp_file):
        print(f"Using cached build: {output_file}")
    else:
        print("Compiling the C++ code...")

        if VISTA:
            METIS_PREFIX = os.environ.get("TACC_METIS_DIR")
            METIS_INC    = os.path.join(METIS_PREFIX, "include")
            METIS_LIB    = os.path.join(METIS_PREFIX, "lib")
            METIS_LIB64  = os.path.join(METIS_PREFIX, "lib64")

            ext_modules = [
                Extension(
                    module_name,
                    sources=[cpp_file],
                    include_dirs=[
                        pybind11.get_include(),
                        pybind11.get_include(user=True),
                        "src/include",
                        METIS_INC,
                    ],
                    library_dirs=[METIS_LIB],
                    libraries=["metis"],                  # <-- drop "GKlib"
                    language="c++",
                    define_macros=[("IDXTYPEWIDTH", "32"), ("REALTYPEWIDTH", "64")],
                    extra_compile_args=["-std=c++17", "-O3", "-fPIC"],  # <-- GCC/Clang flags
                    extra_link_args=[f"-Wl,-rpath,{METIS_LIB}", f"-Wl,-rpath,{METIS_LIB64}"],        # ensure libmetis is found at runtime
                )
            ] 
        if WINDOWS:

            # Get vcpkg root directory
            vcpkg_root = os.path.expanduser("~/apps/vcpkg")  # XXXXX Make this general for any computer!!!

            # Define the extension
            ext_modules = [
                Extension(
                    module_name,
                    sources=[cpp_file],
                    include_dirs=[
                        pybind11.get_include(),
                        os.path.join(vcpkg_root, "installed/x64-windows/include"),
                        "src/include"
                    ],
                    library_dirs=[os.path.join(vcpkg_root, "installed/x64-windows/lib")],
                    libraries=["metis", "GKlib"],
                    language="c++",
                    extra_compile_args=["/std:c++17", "/Zi", "/Od", "/EHsc"],
                )
            ]

        # ext_modules = [
        #     Extension(
        #         module_name,
        #         sources=[cpp_file],
        #         include_dirs=[
        #             pybind11.get_include(),
        #             os.path.join(vcpkg_root, "installed/x64-windows/include"),
        #             "src/include"
        #         ],
        #         library_dirs=[os.path.join(vcpkg_root, "installed/x64-windows/lib")],
        #         libraries=["metis"],
        #         language="c++",
        #         extra_compile_args=["/std:c++17", "/Zi", "/Od", "/EHsc"],
        #     )
        # ]        

        # Dynamically build the extension
        class BuildExt(build_ext):
            def build_extensions(self):
                for ext in self.extensions:
                    if WINDOWS:
                        ext.extra_compile_args = ["/std:c++17", "/Zi", "/Od", "/EHsc"]
                    elif VISTA:
                        ext.extra_compile_args = ["-std=c++17", "-O3", "-fPIC"]
                    else:
                        raise Exception("Unsupported platform")
                    #  ext.extra_compile_args = ["-std=c++17", "-g", "-O0", "-fno-omit-frame-pointer", "-march=native", "-DDEBUG"]
                super().build_extensions()

        setup(
            name=module_name,
            ext_modules=ext_modules,
            cmdclass={"build_ext": BuildExt},
            script_args=["build_ext", "--inplace"],
        )

    # Find the compiled shared object file
    if os.name == 'nt':  #windows
        module_files = glob.glob(f"{module_name}*.pyd")
    else:
        module_files = glob.glob(f"{module_name}*.so")

    if not module_files:
        raise ImportError(f"Compiled shared library for {module_name} not found.")
    module_path = module_files[0]

    # Load the module dynamically
    spec = importlib.util.spec_from_file_location(module_name, module_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    return module


if __name__ == "__main__":
    # Get the project root directory (src folder)
    project_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    
    # Set paths relative to project root (.cpp to py module)
    cpp_file = os.path.join(project_root, "grid", "read_and_process_grid.cpp")

    # Get the command line arguments
    parser = argparse.ArgumentParser(description="Run GPU SCHISM on a case directory")
    parser.add_argument("inDir", help="path to SCHISM case directory")
    parser.add_argument("--outDir", default=None,
                        help="output directory (default: inDir/gpuoutput)")
    parser.add_argument("--nGpus", type=int, default=1, help="number of GPUs (default: 1)")
    args = parser.parse_args()
    in_dir = os.path.abspath(args.inDir)
    if not os.path.isdir(in_dir):
        parser.error(f"case directory not found: {in_dir}")
    if args.outDir is None:
        out_dir = os.path.join(in_dir, "gpuoutput")
    else:
        out_dir = os.path.abspath(args.outDir)
    print("in_dir:", in_dir)
    print("out_dir:", out_dir)

    print("Looking for file at:", os.path.abspath(cpp_file))
    module = compile_and_import("test", cpp_file)

   

    from iop.readTides import read_bctides

    #new40: this reads in nothing?
    namelist = readNamelist(in_dir)


    hgrid_file    = os.path.join(in_dir, 'hgrid.gr3')
    hgrid_ll_file = os.path.join(in_dir, 'hgrid.ll')
    vgrid_file    = os.path.join(in_dir, 'vgrid.in')

    # Initialize the CUDA functions

    configCuda = ckw.initCudaDeviceConfig(args.nGpus)


    numPartitions = ckw.configCuda.deviceCount
    i34, partElements, partNodes, partSides, elnode, elside, nodeCoords, \
        nodeCoords_ll, ic3, isdel, isidenode,isbnd, nond, nlnd, iond, ilnd, nodeNeighElems, nodeNeighNodes, \
        numPartElements, numPartNodes, numPartSides, numPartBoundaryNodes, numPartBoundarySides = \
            module.readHGrid(hgrid_file, hgrid_ll_file, numPartitions, namelist.opt.ncor)

    # Initialize the solver
    if numPartitions <= -1:  # I have REMOVED THIS XXXXX
        N = nodeCoords.shape[1] # The size of the matrix is equal to the number of nodes.
        NNZ = nodeNeighNodes[0].size + N   # The total number of non-zero matrix elements is the number of node neighbors plus the number of nodes.

        solver = PCGSolverMultiGPU(ckw.configCuda, N, NNZ.tolist())
        print(f"Row-block NNZ = {NNZ.tolist()}, N = {N}")

        raise Exception("REMOVE THIS")
        solver = PCGSolver(N, NNZ)
        print(f"Matrix size = {N}, total number of non-zero matrix elements = {NNZ}")

    else:
        # Count nonzeros per row-block A_p (rows owned by partition p, columns = all nodes packed).
        idxStarts = nodeNeighNodes[1] #extract 2nd entry of a py tuple as array (starting global indices)
        idxNeigh = nodeNeighNodes[0]  #1st entry is list of neigb

        # ipart[k] = partition of the row node for the k-th off-diagonal neighbor entry
        ipart = np.repeat(partNodes, np.diff(idxStarts)) #create row struc of owned nodes

        NNZ = np.zeros(numPartitions, dtype=np.int64) #on each GPU
        np.add.at(NNZ, ipart, 1)  # off-diagonals whose row is in partition p
        del ipart

        N = [int(np.sum(partNodes == part)) for part in range(numPartitions)] #on each GPU (matrix dim)
        NNZ += np.asarray(numPartNodes, dtype=np.int64)  # + diagonal per owned row

        if NNZ.sum() != idxNeigh.size + nodeCoords.shape[1]:
            raise Exception(
                f"The number of non-zero matrix elements is not correct. "
                f"Expected {idxNeigh.size + nodeCoords.shape[1]}, got {NNZ.sum()}"
            )

        solver = PCGSolverMultiGPU(ckw.configCuda, N, NNZ.tolist())
        print(f"Row-block NNZ = {NNZ.tolist()}, N = {N}")


    
    
    
    
    # iond/ilnd are (nSegments, maxNodesPerSeg). With 0 segments, shape is (0, 0).
    nope, mnond  = iond.shape
    nland, mnlnd = ilnd.shape
    # ntrs matches schism_init: T and S are on. irange is 0-based and inclusive.
    ntrsBC = [1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    irange0, irange1, acc = [], [], 0
    for n in ntrsBC:
        irange0.append(acc)
        irange1.append(acc + n - 1 if n > 0 else acc)
        acc += n
    bctides = read_bctides(in_dir, nope, mnond, ntrsBC, [irange0, irange1])

    if bctides.nfltype > 0:
        raise NotImplementedError("ifltype=1 (flux.th) is not implemented; use ifltype=2 with a constant flux in bctides.in")
    if cp.any((bctides.itrtype == 1) | (bctides.itrtype == 4)):
        raise NotImplementedError("itrtype 1 (*.th) and itrtype 4 (*3D.th.nc) are not implemented")
    


    [ivcor, nvrt, nzlev, nsiglev], ztot, kb, [h_c, h_s, theta_b, theta_f], sigma_lcl, sigma, cs, dcs = \
        module.readVGrid(vgrid_file, nodeCoords.shape[1])

    # If nws is 2, read the wind rotation angle from the windrot_geo2proj.gr3 file. Otherwise, set it to 0.
    if (namelist.opt.nws == 2):
        wind_rotate_angle = module.readWindRotationAngle(os.path.join(in_dir, 'windrot_geo2proj.gr3'), nodeCoords.shape[1])
    else:
        wind_rotate_angle = np.zeros(nodeCoords.shape[1])



    # Before sending the mesh to the GPU, we need to do some preprocessing, including computing the 
    # interpolation weights.

    # Test the readSflux module
    # nodeCoords[:2,:] = np.deg2rad(nodeCoords[:2,:]) # XXX Why deg2rad?  XXX Why was I doing this? Is important in other contexts???

    sflux = SFlux(in_dir, r'sflux_inputs.txt', nodeCoords_ll) 

    u_air_node = np.zeros(nodeCoords.shape[1])
    v_air_node = np.zeros(nodeCoords.shape[1])
    p_air_node = np.zeros(nodeCoords.shape[1])
    t_air_node = np.zeros(nodeCoords.shape[1])
    q_air_node = np.zeros(nodeCoords.shape[1])
  

  
    # Read in bottom friction coefficients 
    nchi = namelist.opt.nchi
    drag      = np.zeros(1)
    roughness = np.zeros(1)
    rmanning  = np.zeros(1)
    if nchi == 0: # read in drag coefficients for 3D model
        drag    = np.zeros(nodeCoords.shape[1])
        drag[:] = module.readHGridData(os.path.join(in_dir, 'drag.gr3'), nodeCoords.shape[1], elnode.shape[1])

    elif nchi == 1:
        roughness    = np.zeros(nodeCoords.shape[1])
        roughness[:] = module.readHGridData(os.path.join(in_dir, 'rough.gr3'), nodeCoords.shape[1], elnode.shape[1])

    elif nchi == -1:
        rmanning   = np.zeros(nodeCoords.shape[1])
        rmanning[:] = module.readHGridData(os.path.join(in_dir, 'manning.gr3'), nodeCoords.shape[1], elnode.shape[1])

    else:
        raise Exception(f"nchi = {nchi} is not a valid option")

    # Set up initial values for the tracers
    # Cold start (ihot==0): temp.ic/salt.ic when flag_ic(1:2)==1 (vertically homogeneous).
    # True barotropic (ibc==1, ibtp==0): T=10, S=0. flag_ic==2 (ts.ic) / hotstart deferred.
    nNodes = nodeCoords.shape[1]
    nElems = elnode.shape[1]
    temp = np.zeros(nNodes)
    salt = np.zeros(nNodes)
    if namelist.opt.ihot == 0:  # cold start
        
        if namelist.core.ibc == 1 and namelist.core.ibtp == 0:
            # True barotropic (no T/S calculation): fixed I.C., skip .ic files

            temp[:] = 10.0
            salt[:] = 0.0
        else:
            # flag_ic(1)=TEM, flag_ic(2)=SAL; Fortran requires they match
            flag_ic = namelist.opt.flag_ic
            if flag_ic[0] != flag_ic[1]:
                raise Exception('INIT: flag_ic(1) must equal flag_ic(2)')
            if flag_ic[0] == 1:
                # Horizontally varying, vertically uniform: .gr3-format temp.ic / salt.ic
                temp[:] = module.readHGridData(os.path.join(in_dir, 'temp.ic'), nNodes, nElems)
                salt[:] = module.readHGridData(os.path.join(in_dir, 'salt.ic'), nNodes, nElems)
                # Same bounds as Fortran tempmin/max, saltmin/max
                if np.any(temp < -2.0) or np.any(temp > 40.0):
                    raise Exception('Initial invalid T in temp.ic')
                if np.any(salt < 0.0) or np.any(salt > 42.0):
                    raise Exception('Initial invalid S in salt.ic')
            elif flag_ic[0] == 2:
                # Vertically varying, horizontally uniform: ts.ic (not yet)
                raise NotImplementedError('flag_ic=2 (ts.ic) not implemented')
            else:
                raise Exception(f'Unknown flag_ic={flag_ic[0]}')

    # If necessary, read in the diffmin and diffmax files of maximum and minimum diffusivity
    diffmin = np.zeros(1)  # For the case they are not read in, we just allocate one element
    diffmax = np.zeros(1)
    itur = namelist.opt.itur
    if itur in (3, 4, 5):
        nNodes = nodeCoords.shape[1] #better to define these (above) and use consistently?
        nElems = elnode.shape[1]
        diffmin = np.zeros(nNodes)
        diffmax = np.zeros(nNodes)
        diffmin[:] = module.readHGridData(os.path.join(in_dir, 'diffmin.gr3'), nNodes, nElems)
        diffmax[:] = module.readHGridData(os.path.join(in_dir, 'diffmax.gr3'), nNodes, nElems) 

    # TVD/WENO element flags (Fortran itvd_e). Default 0 = always 1st order upwind.
    # Read only when itr_met>=3 and tracers are active (ibc==0 or ibtp==1).
    nElems = elnode.shape[1] #new33: again?
    itvd = np.zeros(nElems, dtype=np.int32)
    if namelist.opt.itr_met >= 3 and (namelist.core.ibc == 0 or namelist.core.ibtp == 1):
        tvdProp = np.loadtxt(os.path.join(in_dir, 'tvd.prop')) #like mlab's load (into an array)
        if tvdProp.ndim != 2 or tvdProp.shape[0] != nElems or tvdProp.shape[1] < 2:
            raise Exception(f'tvd.prop: expected {nElems} lines of (elemIndex, flag)')
        itvd[:] = np.rint(tvdProp[:, 1]).astype(np.int32) #np.rint rounds to nearest int but returns as float
        if np.any((itvd != 0) & (itvd != 1)):
            raise Exception('tvd.prop: Unknown TVD flag (must be 0 or 1)')

    # Generate the constants.h file that will be compiled with the CUDA kernels
    #This modifies some source templates
    processConstants(namelist, bctides, ivcor, nvrt, nzlev, nsiglev, 
                     nope, mnond, nland, mnlnd,
                     numPartNodes,
                     templatePath="kernels/constants_template.h", 
                     outputPath="kernels/constants.h")
    
    #cufunc: shorthand for python/cuda_functions.py (which wraps kernels c++ to be called in py)
    modKernels = cufunc.initializeCudaKernelManager(project_root)

    
    # convert arrays to cupy (Numpy arrays may lose mem)
    i34                  = cp.array(i34,               dtype=cp.int32, order='F') #still global but only used to populate and then discarded. 'F'=FORT
    partElements         = cp.array(partElements,      dtype=cp.int32, order='F')
    partNodes            = cp.array(partNodes,         dtype=cp.int32, order='F')
    partSides            = cp.array(partSides,         dtype=cp.int32, order='F')
    elnode               = cp.array(elnode,            dtype=cp.int32, order='F')
    elside               = cp.array(elside,            dtype=cp.int32, order='F')
    ic3                  = cp.array(ic3,               dtype=cp.int32, order='F')
    isdel                = cp.array(isdel,             dtype=cp.int32, order='F')
    isidenode            = cp.array(isidenode,         dtype=cp.int32, order='F')
    #isbnd>=0 for open bnd nodes; -1 for internal nodes; -2 on land bnd (not on open)
    #isbnd>=0 pts to open bnd seg (last one wins)
    isbnd                = cp.array(isbnd,             dtype=cp.int32, order='F')
    nond                 = cp.array(nond,              dtype=cp.int32, order='F')
    nlnd                 = cp.array(nlnd,              dtype=cp.int32, order='F')
    iond                 = cp.array(iond,              dtype=cp.int32, order='F')
    ilnd                 = cp.array(ilnd,              dtype=cp.int32, order='F')
    nodeNeighNodesStart  = cp.array(nodeNeighNodes[1], dtype=cp.int32, order='F')
    nodeNeighNodes       = cp.array(nodeNeighNodes[0], dtype=cp.int32, order='F')
    nodeNeighElemsStart  = cp.array(nodeNeighElems[1], dtype=cp.int32, order='F')
    nodeNeighElems       = cp.array(nodeNeighElems[0], dtype=cp.int32, order='F')
    nodeCoords           = cp.array(nodeCoords,        dtype=cp.float64, order='F')
    nodeCoords_ll        = cp.array(nodeCoords_ll,     dtype=cp.float64, order='F')
    wind_rotate_angle    = cp.array(wind_rotate_angle, dtype=cp.float64, order='F')

    ztot                 = cp.array(ztot,              dtype=cp.float64, order='F')
    sigma_lcl            = cp.array(sigma_lcl,         dtype=cp.float64, order='F') 
    kb                   = cp.array(kb,                dtype=cp.int32,   order='F')
    sigma                = cp.array(sigma,             dtype=cp.float64, order='F')
    cs                   = cp.array(cs,                dtype=cp.float64, order='F')
    dcs                  = cp.array(dcs,               dtype=cp.float64, order='F')

    drag                 = cp.array(drag,              dtype=cp.float64, order='F')
    roughness            = cp.array(roughness,         dtype=cp.float64, order='F')
    rmanning             = cp.array(rmanning,          dtype=cp.float64, order='F')

    diffmin              = cp.array(diffmin,           dtype=cp.float64, order='F')
    diffmax              = cp.array(diffmax,           dtype=cp.float64, order='F')

    temp                 = cp.array(temp,              dtype=cp.float64, order='F')
    salt                 = cp.array(salt,              dtype=cp.float64, order='F')

    itvd                 = cp.array(itvd,              dtype=cp.int32,   order='F')



   

    print(f"Found {ckw.configCuda.deviceCount} GPUs")
    print(">>>> 1")
    cufunc.initTidalHarmonicConstituents(bctides.amig, bctides.face, bctides.ff)
    print(">>>> 2")
    # This list stores references to the device memory of the local arrays. This ensures that the memory is not freed until the mesh is destroyed.
    deviceMemRef = [ztot, sigma, cs, dcs]


    numNodes = nodeCoords.shape[1]
    numElements = elnode.shape[1]
    numSides = isdel.shape[1]  
    print(f">>>>> 3 numNodes = {numNodes}, numElements = {numElements}, numSides = {numSides}")

    
    # Get the struct sizes
    sizes = cp.zeros(6, dtype=cp.int32)
    cufunc.getStructSizes(sizes)
    [nodesSize, elemsSize, sidesSize, boundaryNodesSize, sideBoundarySize, segmentSize] = sizes.tolist()
    print(f">>>>> 4 nodesSize = {nodesSize}, elemsSize = {elemsSize}, sidesSize = {sidesSize}, boundaryNodesSize = {boundaryNodesSize}, sideBoundarySize = {sideBoundarySize}, segmentSize = {segmentSize}")


    # XXXXX Remember to remove
    # Compute the maximum number of nodes, elements, and sides per partition
    # numPartElements = []
    # numPartNodes = []
    # numPartSides = []
    # numPartBoundaryNodes = []
    # numPartBoundarySides = [] 
    # for ipart, device_id in enumerate(ckw.configCuda.devices):

    #     # Count the number of elements in the partition
    #     numPartElements.append((partElements == ipart).sum().get())
    #     print(f"Partition {ipart} has {numPartElements} elements")

    #     # Count the number of nodes in the partition
    #     numPartNodes.append((partNodes == ipart).sum().get())
    #     print(f"Partition {ipart} has {numPartNodes} nodes")

    #     # Count the number of sides in the partition
    #     numPartSides.append((partSides == ipart).sum().get())
    #     print(f"Partition {ipart} has {numPartSides} sides")
       
    #     # Count the number of boundary nodes in the partition
    #     # idxBndNodes = cp.unique(cp.concatenate([ilnd.flatten(), iond.flatten()]))
    #     # XXXXX The whole computation of the number of boundary nodes and sides is wrong. 
    #     print("REMEMBER TO FIX THIS*****")
    #     idxBndNodes = cp.append(cp.unique(iond.flatten()), cp.unique(ilnd.flatten()))
    #     idxBndNodes = idxBndNodes[idxBndNodes >= 0]
    #     numPartBoundaryNodes.append((partNodes[idxBndNodes] == ipart).sum().get())
    #     print(f"Partition {ipart} has {numPartBoundaryNodes} boundary nodes")
       
    #     # Count the number of boundary sides in the partition
    #     numPartBoundarySides.append((partSides[idxBndSides] == ipart).sum().get())
    #     # numPartBoundarySides.append((partSides[cp.unique(ilnd)] == ipart).sum().get())
    #     print(f"Partition {ipart} has {numPartBoundarySides} boundary sides")


    monitor.init(numNodes, numElements, numSides, numPartBoundarySides, nvrt) # XXX not valid for multiGPU
    print(f">>>>> 5 monitor initialized")
       
    nodesMemList = []
    elemsMemList = []
    sidesMemList = []
    boundaryNodesMemList = []
    boundarySidesMemList = []
    segmentMemList       = []
    landNodeBndMemList   = []
    landSegMemList       = []
    #Following is how to alloc mem in each device
    for ipart, device_id in enumerate(ckw.configCuda.devices):
        with cp.cuda.Device(device_id):
            print(f">>>>> 6 device {device_id} initialized")
            # Create the local device arrays.
            i34_part    = cp.array(i34[partElements == ipart])
            elnode_part = cp.array(elnode[:, partElements == ipart])

            # Reserves GPU memory for the structs
            nodesMem = cp.zeros(max(numPartNodes   ).item()*nodesSize, dtype=cp.int8)
            elemsMem = cp.zeros(max(numPartElements).item()*elemsSize, dtype=cp.int8)
            sidesMem = cp.zeros(max(numPartSides   ).item()*sidesSize, dtype=cp.int8)

            # Memory for boundary nodes objects in each partition (We store in each device the BoundaryNodes objects 
            # corresponding to the nodes in the partition)
            boundaryNodesMem = cp.zeros(max(numPartBoundaryNodes)*boundaryNodesSize, dtype=cp.int8)

            boundarySidesMem  = cp.zeros((max(numPartBoundarySides)+1)*sideBoundarySize,  dtype=cp.int8)

            # We save all the open boundary segment info in all partitions, indexed by open segment (0..nope-1).
            segmentMem = cp.zeros(iond.shape[0]*segmentSize, dtype=cp.int8)

            # Memory for the land boundary nodes and segments. All land nodes and sides in the partition share these single objects.
            landNodeBndMem = cp.zeros(1 * boundaryNodesSize, dtype=cp.int8)
            landSegMem     = cp.zeros(1 * segmentSize, dtype=cp.int8)

            # Need to store the pointers to be used later in createMesh and populateMesh
            boundaryNodesMemList.append(boundaryNodesMem.data.ptr)
            boundarySidesMemList.append(boundarySidesMem.data.ptr)
            segmentMemList      .append(segmentMem.data.ptr)
            landNodeBndMemList  .append(landNodeBndMem.data.ptr)
            landSegMemList      .append(landSegMem.data.ptr)

            nodesMemList.append(nodesMem.data.ptr)  #add the next entry of the list
            elemsMemList.append(elemsMem.data.ptr)
            sidesMemList.append(sidesMem.data.ptr)

            # Add the arrays to the device memory reference list. This ensures that the memory is not freed until the mesh is destroyed.
            deviceMemRef.append([i34_part, elnode_part, nodesMem, elemsMem, sidesMem, boundaryNodesMem, boundarySidesMem, segmentMem,
                                 landNodeBndMem, landSegMem])
    #End for device

    # Create the arrays of pointers to the start of the device memory
    # These reside on host
    nodesPtr = cp.array(nodesMemList, dtype=cp.uintp)
    elemsPtr = cp.array(elemsMemList, dtype=cp.uintp)
    sidesPtr = cp.array(sidesMemList, dtype=cp.uintp)

    partNodeNeighNodesMem      = []
    partNodeNeighElemsMem      = []
    partNodePermutationSortMem = []
    partCoeffMatrixMem         = []

    # Create the local node and element neighbor arrays
    # No overlaps btw devices
    for ipart, device_id in enumerate(ckw.configCuda.devices):
        with cp.cuda.Device(device_id):

            maskNodesPart = (partNodes == ipart)
            maskElemsPart = (partElements == ipart)

            partNodeNeighNodesSize = maskNodesPart.sum().item()
            partNodeNeighElemsSize = maskElemsPart.sum().item()

            # compute the local size of the node and element neighbor arrays  XXXX is the [maskNodesPart] below correct?
            # mask array dim matches the resultant 1D array (nodeNeighNodesStart dim is 1+np)
            #partNodeNeighNodesCount is 1D array with # of nbr nodes for resident nodes
            partNodeNeighNodesCount = (nodeNeighNodesStart[1:][maskNodesPart] - nodeNeighNodesStart[:-1][maskNodesPart])
            partNodeNeighElemsCount = (nodeNeighElemsStart[1:][maskNodesPart] - nodeNeighElemsStart[:-1][maskNodesPart])


            #new40: AI says we need to use append() like above
            pointerSize = cp.dtype(cp.uintp).itemsize 
            partNodeNeighNodesMem      += [cp.zeros(partNodeNeighNodesCount.sum().item()*pointerSize, dtype=cp.int8)]
            partNodeNeighElemsMem      += [cp.zeros(partNodeNeighElemsCount.sum().item()*pointerSize, dtype=cp.int8)]
            partNodePermutationSortMem += [cp.zeros(partNodeNeighNodesCount.sum().item(), dtype=cp.int16)]
            partCoeffMatrixMem         += [cp.zeros(partNodeNeighNodesCount.sum().item(), dtype=cp.float64)]
    #End for device

    print(f"SIZE OF partCoeffMatrixMem = {partCoeffMatrixMem[0].size}") # XXXXXX REMOVE
    print(f"zeros in partNodeNeighNodesCount = {(partNodeNeighNodesCount == 0).sum().get()}")
    print(f"max in partNodeNeighNodesCount = {partNodeNeighNodesCount.max().get()}")
    print(f"min in partNodeNeighNodesCount = {partNodeNeighNodesCount.min().get()}")
 


    
    # Create arrays that convert from global indices to (partition,localIdx)
    # These arrays will be released after building the mesh
    # Reserve on dev 0 but accessible by other devices
    with cp.cuda.Device(0):
        localNodeIndices = cp.zeros(numNodes,    dtype=cp.int32)
        localElemIndices = cp.zeros(numElements, dtype=cp.int32)
        localSideIndices = cp.zeros(numSides,    dtype=cp.int32)
        localNodePart    = cp.zeros(numNodes,    dtype=cp.int32)  #partition/device #
        localElemPart    = cp.zeros(numElements, dtype=cp.int32)
        localSidePart    = cp.zeros(numSides,    dtype=cp.int32)
        
        for ipart in range(ckw.configCuda.deviceCount):
            
            maskNodesPart = (partNodes == ipart)
            maskElemsPart = (partElements == ipart)
            maskSidesPart = (partSides == ipart)

            # Given a global index, this array will return the local index
            # init as 0 (above) is fine as 1 (and 1 only) part will own a node
            # Local numbering follows global order
            localNodeIndices[maskNodesPart] = cp.arange(numPartNodes[ipart])
            localElemIndices[maskElemsPart] = cp.arange(numPartElements[ipart])
            localSideIndices[maskSidesPart] = cp.arange(numPartSides[ipart])

            # Given a global index, this array will return the partition index
            localNodePart   [maskNodesPart] = ipart
            localElemPart   [maskElemsPart] = ipart
            localSidePart   [maskSidesPart] = ipart

    # Creates the mesh object on each GPU. This function mostly deals with letting the GPU know
    # which memory is being used by the mesh, both locally and in other GPUs.
    for ipart, device_id in enumerate(ckw.configCuda.devices):
        with cp.cuda.Device(device_id):
            numSegments = iond.shape[0]
            cufunc.createMesh(ipart, numNodes, numElements, numSides, numSegments,
                              numPartNodes[ipart], numPartElements[ipart], numPartSides[ipart],  
                              max(numPartNodes), max(numPartElements), max(numPartSides),
                              landNodeBndMemList[ipart], landSegMemList[ipart],
                              nodesPtr, elemsPtr, sidesPtr,
                              nodesMemList[ipart], elemsMemList[ipart], sidesMemList[ipart],
                              partNodeNeighNodesMem[ipart], partNodeNeighElemsMem[ipart], 
                              partNodePermutationSortMem[ipart],
                              partCoeffMatrixMem[ipart],
                              boundaryNodesMemList[ipart], boundarySidesMemList[ipart], segmentMemList[ipart],
                              kb, h_c.item(), h_s.item(), theta_b.item(), theta_f.item(), sigma, ztot, cs, dcs,
                              monitor.debugPlot.data.ptr, monitor.debugPlotIdx.data.ptr)



    sizes = {'global': 1, 'nodes': max(numPartNodes), 'elements': max(numPartElements), 'sides': max(numPartSides),
             'nodeBnd': max(numPartBoundaryNodes), 'sideBnd': max(numPartBoundarySides)}
    cufunc.initializeCudaFunctions(sizes)


    # Per-partition populate inputs (built once)
    # Init as list (of dict)
    partPopulate = []
    for ipart, device_id in enumerate(ckw.configCuda.devices):
        with cp.cuda.Device(device_id):
            maskNodesPart = (partNodes == ipart)
            maskElemsPart = (partElements == ipart)
            maskSidesPart = (partSides == ipart)
            nodeCoords_llPart = cp.zeros((0, 0), dtype=cp.float64, order='F')
            use_ll = nodeCoords_ll.shape[0] > 0
            if use_ll:
                nodeCoords_llPart = nodeCoords_ll[:, maskNodesPart].copy(order='F')
            partNodeNeighNodesCount = (
                nodeNeighNodesStart[1:][maskNodesPart] - nodeNeighNodesStart[:-1][maskNodesPart]
            )
            partNodeNeighElemsCount = (
                nodeNeighElemsStart[1:][maskNodesPart] - nodeNeighElemsStart[:-1][maskNodesPart]
            )
            localNodeNeighNodesStart = cp.zeros(partNodeNeighNodesCount.size + 1, dtype=cp.int32)
            localNodeNeighNodesStart[1:] = cp.cumsum(partNodeNeighNodesCount)
            localNodeNeighElemsStart = cp.zeros(partNodeNeighElemsCount.size + 1, dtype=cp.int32)
            localNodeNeighElemsStart[1:] = cp.cumsum(partNodeNeighElemsCount)
            #maskNodesPart.size=npgb
            globalNodeIndices = cp.arange(maskNodesPart.size, dtype=cp.int32)[maskNodesPart]
            globalElemIndices = cp.arange(maskElemsPart.size, dtype=cp.int32)[maskElemsPart]
            globalSideIndices = cp.arange(maskSidesPart.size, dtype=cp.int32)[maskSidesPart]
            if (globalNodeIndices.size != numPartNodes[ipart]
                    or globalElemIndices.size != numPartElements[ipart]
                    or globalSideIndices.size != numPartSides[ipart]):
                raise ValueError(f"Partition {ipart}: global index sizes do not match partition counts")
            #sharedIdx* seem open bnd node/side counter shared among all threads. Init as -1
            partPopulate.append({
                'device_id': device_id,
                'sharedIdxNodeBoundary': cp.zeros(1, dtype=cp.int32) - 1,
                'sharedIdxSideBoundary': cp.zeros(1, dtype=cp.int32) - 1,
                'i34Part': i34[maskElemsPart].copy(order='F'),
                'elnodePart': elnode[:, maskElemsPart].copy(order='F'),
                'elsidePart': elside[:, maskElemsPart].copy(order='F'),
                'nodeCoordsPart': nodeCoords[:, maskNodesPart].copy(order='F'),
                'nodeCoords_llPart': nodeCoords_llPart,
                'use_ll': use_ll,
                'windRotateAnglePart': wind_rotate_angle[maskNodesPart].copy(order='F'),
                'localNodeNeighNodesStart': localNodeNeighNodesStart,
                'localNodeNeighElemsStart': localNodeNeighElemsStart,
                'globalNodeIndices': globalNodeIndices,
                'globalElemIndices': globalElemIndices,
                'globalSideIndices': globalSideIndices,
            })

    # Phase 1: all nodes on all GPUs (each GPU init its portion of data)
    for ipart, pd in enumerate(partPopulate):
        with cp.cuda.Device(pd['device_id']):
            print(f"HERE device {ipart} populateNodes")
            cufunc.populateNodes(
                pd['i34Part'], isbnd, pd['sharedIdxNodeBoundary'],
                pd['nodeCoordsPart'], pd['nodeCoords_llPart'], pd['use_ll'], pd['windRotateAnglePart'],
                nodeNeighNodesStart, nodeNeighNodes,
                nodeNeighElemsStart, nodeNeighElems,
                partNodePermutationSortMem[ipart], solver.csr_data(ipart),
                pd['localNodeNeighNodesStart'], pd['localNodeNeighElemsStart'],
                pd['globalNodeIndices'], pd['globalElemIndices'], pd['globalSideIndices'],
                localNodeIndices, localElemIndices, localSideIndices,
                localNodePart, localElemPart, localSidePart,
                drag, roughness, rmanning, diffmin, diffmax, temp, salt, kb, sigma_lcl)

    
    for ipart, pd in enumerate(partPopulate):
        print(f"HERE device {ipart} populateNodes2")
        with cp.cuda.Device(pd['device_id']):
            cufunc.populateNodes2(
                    pd['localNodeNeighNodesStart'],
                    solver.csr_indices(ipart),
                    solver.csr_indptr(ipart))

    #new32
    # Phase 2: all sides
    for ipart, pd in enumerate(partPopulate):
        with cp.cuda.Device(pd['device_id']):
            print(f"HERE device {ipart} populateSides")
            cufunc.populateSides(
                pd['i34Part'], pd['sharedIdxSideBoundary'],
                pd['nodeCoordsPart'], pd['nodeCoords_llPart'], pd['use_ll'],
                pd['windRotateAnglePart'],
                isdel, isidenode, isbnd,
                nond, nlnd, iond, ilnd,
                nodeNeighNodesStart, nodeNeighNodes,
                nodeNeighElemsStart, nodeNeighElems,
                pd['globalNodeIndices'], pd['globalElemIndices'], pd['globalSideIndices'],
                localNodeIndices, localElemIndices, localSideIndices,
                localNodePart, localElemPart, localSidePart,
                drag, roughness)
    # Phase 3: all elements
    for ipart, pd in enumerate(partPopulate):
        with cp.cuda.Device(pd['device_id']):
            print(f"HERE device {ipart} populateElements")
            cufunc.populateElements(
                pd['i34Part'], pd['elnodePart'], pd['elsidePart'],
                pd['nodeCoordsPart'], pd['nodeCoords_llPart'], pd['use_ll'],
                pd['windRotateAnglePart'],
                isdel, isidenode, isbnd,
                nond, nlnd, iond, ilnd,
                nodeNeighNodesStart, nodeNeighNodes,
                nodeNeighElemsStart, nodeNeighElems,
                pd['globalNodeIndices'], pd['globalElemIndices'], pd['globalSideIndices'],
                localNodeIndices, localElemIndices, localSideIndices,
                localNodePart, localElemPart, localSidePart,
                drag, roughness, itvd)
    # Phase 4: finalize mesh (needs sharedIdx from phases 1 and 2)
    for ipart, pd in enumerate(partPopulate):
        with cp.cuda.Device(pd['device_id']):
            cufunc.populateMesh(
                pd['i34Part'], pd['elnodePart'], pd['elsidePart'],
                pd['nodeCoordsPart'], pd['nodeCoords_llPart'], pd['use_ll'],
                pd['windRotateAnglePart'], pd['sharedIdxNodeBoundary'], pd['sharedIdxSideBoundary'],
                isdel, isidenode, isbnd,
                nond, nlnd, iond, ilnd,
                nodeNeighNodesStart, nodeNeighNodes,
                nodeNeighElemsStart, nodeNeighElems,
                pd['globalNodeIndices'], pd['globalElemIndices'], pd['globalSideIndices'],
                localNodeIndices, localElemIndices, localSideIndices,
                localNodePart, localElemPart, localSidePart,
                drag, roughness,
                bctides.emo, bctides.efa,
                bctides.umo, bctides.ufa,
                bctides.vmo, bctides.vfa)
    # Phase 5: boundary nodes
    if namelist.core.ntracer != acc:
        raise Exception(f'ntracer ({namelist.core.ntracer}) does not match T,S tracers ({acc})')
    # T and S are the first acc rows, one tracer each.
    # itrtype, trobc: (natrm, nope). trth: (mntracers, 1, 1, nope).
    itrtypeTr = bctides.itrtype[:acc]
    trobcTr   = bctides.trobc[:acc]
    trthTr    = bctides.trth[:acc, 0, 0, :]
    for ipart, pd in enumerate(partPopulate):
        with cp.cuda.Device(pd['device_id']):
            cufunc.populateBoundaryNodes(
                nond, iond,
                bctides.emo, bctides.efa,
                bctides.umo, bctides.ufa,
                bctides.vmo, bctides.vfa,
                bctides.ifltype, bctides.iettype, bctides.qthcon, bctides.eth,
                itrtypeTr, trobcTr, trthTr)

    # Phase 6: boundary sides
    for ipart, pd in enumerate(partPopulate):
        with cp.cuda.Device(pd['device_id']):
            cufunc.populateBoundarySides(
                nond, iond,
                bctides.emo, bctides.efa,
                bctides.umo, bctides.ufa,
                bctides.vmo, bctides.vfa,
                bctides.ifltype, bctides.iettype, bctides.qthcon)

    # initialize the module for bringing memory from the GPU to the CPU
    globalNodeIndices = []
    globalElemIndices = []
    globalSideIndices = []
    for pd in partPopulate:
        globalNodeIndices.append(pd['globalNodeIndices'])
        globalElemIndices.append(pd['globalElemIndices'])
        globalSideIndices.append(pd['globalSideIndices'])
    dtoh = DeviceToHost(numNodes, numElements, numSides, numPartBoundarySides, nvrt, 
                        globalNodeIndices, globalElemIndices, globalSideIndices, 
                        ckw.configCuda)
    


    ntime, nrec = schism_init(namelist.core, namelist.opt)

    # Initial nodal bottom index (0-based); getNodeVar returns a view into dtoh's buffer.
    kbInit = dtoh.getNodeVar("kb").copy()

    initializeOutput(out_dir, numNodes, numElements, numSides, nvrt, nodesSize, elemsSize, sidesSize, kbInit)

    # # XXXXXXXXXXXX THIS GENERATE PTX FILES FOR THE KERNELS
    # # TO BE REMOVED BEFORE RELEASE
    # # UNCOMMENT THE CODE BELOW TO GENERATE PTX FILES FOR THE KERNELS
    # import cupy as cp
    # read_u64 = cp.RawKernel(r'''
    # extern "C" __global__ void read_u64(const unsigned long long* p, unsigned long long* out) { *out = *p; }
    # ''', 'read_u64')

    # m = modKernels.get_global("mesh")                                  # address of the global `mesh`
    # mesh_ptr = int(cp.ndarray((1,), cp.uint64, memptr=m)[0])           # value of `mesh`
    # out = cp.zeros(1, dtype=cp.uint64)
    # read_u64((1,), (1,), (cp.uint64(mesh_ptr + 48), out))              # GPU reads 8 bytes at mesh + 48
    # sides_ptr = int(out[0])
    # print(hex(mesh_ptr), hex(sides_ptr), sides_ptr % 16)

    profiler = LineProfiler() 
    schism_step_wrapped = profiler(schism_step)
    profiler.add_function(solveWaveEquation)

    profiler.add_function(solver.solve)

    profiler.add_function(computeMeteorologicalForcing)
    profiler.add_function(computeTransport)
    profiler.add_function(SFlux.getWinds)
    profiler.add_function(SFlux.getCombinedData)

    from iop.readSflux import SFlux, DatasetInfo
    profiler.add_function(DatasetInfo.getData)
    profiler.add_function(DatasetInfo.interpInTime)
    profiler.add_function(DatasetInfo.readData)
    profiler.add_function(DatasetInfo.interpGrid)
    # profiler.add_function(SFlux.cacheGet)
    # profiler.add_function(SFlux.cachePut)


    start_time = time.time()
    time1 = time.time()
    # for it in range(1, ntime + 1, 1):
    # cp.cuda.profiler.start()
    for it in range(1, 300, 1):
        print(f"> Step {it}, simulation time: {it*namelist.core.dt:.2f} s")
        schism_step_wrapped(it, namelist, bctides, sflux, solver)

        # schism_step(it, namelist, bctides, sflux, solver)

        writeOutput(dtoh, it, namelist.core, namelist.opt)
        # if it % 100 == 0:
        #     monitor.plotSideVar("u", 0)

        time2 = time.time()
        print(f"Time per step: {time2 - time1:.3f} s")
        time1 = time2
        pass

    # cp.cuda.profiler.stop() 
    print(f"Output time: {getOutputTime():.3f} s")
    end_time = time.time()
    total_time = end_time - start_time
    print(f"\nTotal execution time: {total_time:.3f} s")
    print(f"Average time per step: {(total_time/ntime):.5f} s")

    profiler.print_stats()    
    pass


    

    
