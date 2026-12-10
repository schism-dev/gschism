import os
import cupy as cp
import numpy as np
import netCDF4 as nc
import time 
from iop.deviceToHost import DeviceToHost
from python.schism_consts import DEBUG


path = None
nNodes = None
nElements = None
nSides = None
nLayers = None
sizeNode = None
sizeElem = None
sizeSide = None
dataC = None
dataU = None
dataV = None
dataW = None
dataZ = None
dataWElem = None
dataVisc = None
dataTke = None
dataMxl = None
dataTemp = None
dataSalt = None
dataRho = None
dataBccX = None
dataBccY = None
fileNum = 0
outputTime = 0.0
totalTRFile = None
ntracersOut = 2

# Initial nodal bottom index (0-based, int32, numNodes), read once after schism_init.
# Fixed for the run (Fortran kbp00 = kbInit + 1); used for bottom_index_node and below-bed fill.
kbInit = None
# Below-bed node layers (bool, nvrt x numNodes, true where k < kbInit). Built once from kbInit.
belowBed = None

paramsCompression = {'zlib': False}

# netCDF default float fill (NF90_FILL_FLOAT in Fortran); written below the bed, as Fortran does.
fillFloat = np.float32(nc.default_fillvals['f4'])


def initializeOutput(basePath, numNodes, numElements, numSides, numLayers, nodeSize, elemSize, sideSize, kbNode, ntracers=2):
    
    global path, nNodes, nElements, nSides, nLayers, sizeNode, sizeElem, sizeSide, kbInit, belowBed
    global totalTRFile, ntracersOut
    path = basePath
    kbInit = kbNode
    belowBed = np.arange(numLayers, dtype=np.int32)[:, np.newaxis] < kbInit[np.newaxis, :]
    nNodes = numNodes
    nElements = numElements
    nSides = numSides
    nLayers = numLayers
    sizeNode = nodeSize
    sizeElem = elemSize
    sizeSide = sideSize
    ntracersOut = ntracers
    os.makedirs(path, exist_ok=True)
    if DEBUG:
        assert totalTRFile is None, "initializeOutput called more than once"
        # Fortran schism_init: open(25,...,'total_TR.out',status='replace')
        totalTRFile = open(os.path.join(path, "total_TR.out"), "w")


def writeTotalTR(timeSec, masses):
    # Fortran: write(25,*) real(time/86400.d0), swild3(1:ntracers)
    global totalTRFile
    if not DEBUG:
        return
    assert totalTRFile is not None, "writeTotalTR before initializeOutput"
    tDays = float(np.float32(timeSec / 86400.0))
    parts = [f"{tDays:.7E}"]
    for m in masses:
        parts.append(f"{float(m):.15g}")
    totalTRFile.write("  " + "   ".join(parts) + "\n")
    totalTRFile.flush()


def writeOutput(dtoh: DeviceToHost, it: int, core, opt):
    # Write the output files
    global dataC, dataU, dataV, dataW, dataZ, dataWElem, dataVisc, dataTke, dataMxl, dataTemp, dataSalt, dataRho, dataBccX, dataBccY, fileNum, sizeNode, outputTime
    

    ihfskip = core.ihfskip
    nspool  = core.nspool
    dt      = core.dt
    timesPerFile = ihfskip // nspool
    
    if (it % nspool) != 0:
        return

    if (it-nspool) % ihfskip == 0:
        if dataC is not None:
            dataC.close()
            dataU.close()
            dataV.close()
            dataZ.close()
            dataW.close() 
            dataWElem.close()
            dataVisc.close()
            dataTke.close()
            dataMxl.close()
            dataTemp.close()
            dataSalt.close()
            dataRho.close()
            dataBccX.close()
            dataBccY.close()

        fileNum += 1

        ifile=(it-1)/ihfskip+1
        dataC, dataU, dataV, dataW, dataZ, dataWElem, dataVisc, dataTke, dataMxl, dataTemp, dataSalt, dataRho, dataBccX, dataBccY = createNetCDFFileHeaders(fileNum, nNodes, nElements, nSides, nLayers, opt)


    if dataC is None:
        return
    
    outputTime -= time.perf_counter()
    

    idxTime = ((it // nspool) - 1) % timesPerFile

    # Horizontal geometric variables are only written once per file
    if idxTime == 0:

        xy_cpu = dtoh.getNodeVar("outputCoords")
        dataC.variables['SCHISM_hgrid_node_x'][:] = xy_cpu[0, :]
        dataC.variables['SCHISM_hgrid_node_y'][:] = xy_cpu[1, :]
        del xy_cpu

        xy_cpu = dtoh.getSideVar("outputCoords")
        dataC.variables['SCHISM_hgrid_edge_x'][:] = xy_cpu[0, :]
        dataC.variables['SCHISM_hgrid_edge_y'][:] = xy_cpu[1, :]
        del xy_cpu

        xy_cpu = dtoh.getElementVar("outputCoords")
        dataC.variables['SCHISM_hgrid_face_x'][:] = xy_cpu[0, :]
        dataC.variables['SCHISM_hgrid_face_y'][:] = xy_cpu[1, :]
        del xy_cpu

        view = dtoh.getElementVar("FaceIndices")
        faceIndices_cpu = view.astype(np.int64)
        nSCHISM_hgrid_face_nodes_var = dataC.variables['SCHISM_hgrid_face_nodes']
        nSCHISM_hgrid_face_nodes_var[:] = faceIndices_cpu
        del faceIndices_cpu

        n1_cpu = dtoh.getSideVar("n1")
        n2_cpu = dtoh.getSideVar("n2")
        nSCHISM_hgrid_edge_nodes_var = dataC.variables['SCHISM_hgrid_edge_nodes']
        nSCHISM_hgrid_edge_nodes_var[:, 0] = n1_cpu
        nSCHISM_hgrid_edge_nodes_var[:, 1] = n2_cpu
        del n1_cpu, n2_cpu


        depth_cpu = dtoh.getNodeVar("depth")
        depth_var = dataC.variables['depth']
        depth_var[:] = depth_cpu
        del depth_cpu

        dataC.variables['bottom_index_node'][:] = kbInit + 1

        min_depth_var = dataC.variables['minimum_depth']
        min_depth_var[:] = 0.0001

        
    

    # For each variable, get the data from GPU and store it in the NetCDF file.
    # Explicitly delete the data from CPU after storing it in the NetCDF file.
    eta_cpu = dtoh.getNodeVar("eta")
    elevation_var = dataC.variables['elevation']
    elevation_var[idxTime, :] = eta_cpu
    del eta_cpu
 

    u_air_cpu = dtoh.getNodeVar("u_air")
    windSpeedX_var = dataC.variables['windSpeedX']
    windSpeedX_var[idxTime, :] = u_air_cpu[0, :]
    windSpeedY_var = dataC.variables['windSpeedY']
    windSpeedY_var[idxTime, :] = u_air_cpu[1, :]
    del u_air_cpu

    isdry_cpu = dtoh.getNodeVar("isdry")
    dryFlagNode_var = dataC.variables['dryFlagNode']
    dryFlagNode_var[idxTime, :] = isdry_cpu
    del isdry_cpu

    isdry_cpu = dtoh.getSideVar("isdry")
    dryFlagSide_var = dataC.variables['dryFlagSide']
    dryFlagSide_var[idxTime, :] = isdry_cpu
    del isdry_cpu    

    isdry_cpu = dtoh.getElementVar("isdry")
    dryFlagElement_var = dataC.variables['dryFlagElement']
    dryFlagElement_var[idxTime, :] = isdry_cpu
    del isdry_cpu    

    uv = dtoh.getNodeVar("u").copy()
    u_cpu = uv[0, :, :]
    v_cpu = uv[1, :, :]

    u_cpu[belowBed] = fillFloat
    v_cpu[belowBed] = fillFloat


    horizontalVelX_var = dataU.variables['horizontalVelX']
    horizontalVelX_var[idxTime, :, :] = u_cpu.T

    horizontalVelY_var = dataV.variables['horizontalVelY']
    horizontalVelY_var[idxTime, :, :] = v_cpu.T
    del u_cpu, v_cpu, uv

    z_cpu = dtoh.getNodeVar("z")
    z_cpu[belowBed] = fillFloat
    zCoordinates_var = dataZ.variables['zCoordinates']
    zCoordinates_var[idxTime, :, :] = z_cpu.T
    del z_cpu

    w_cpu = dtoh.getNodeVar("w")
    w_cpu[belowBed] = fillFloat
    verticalVel_var = dataW.variables['verticalVelocity']
    verticalVel_var[idxTime, :, :] = w_cpu.T
    del w_cpu


    w_cpu = dtoh.getElementVar("w")
    verticalVelElem_var = dataWElem.variables['verticalVelAtElement']
    verticalVelElem_var[idxTime, :, :] = w_cpu.T
    del w_cpu

    dfv_cpu = dtoh.getNodeVar("dfv")
    print(dfv_cpu.shape, np.nanmin(dfv_cpu), np.nanmax(dfv_cpu), np.isnan(dfv_cpu).sum())
    dfv_cpu[belowBed] = fillFloat
    viscosity_var = dataVisc.variables['viscosity']
    viscosity_var[idxTime, :, :] = dfv_cpu.T
    del dfv_cpu

    tke_cpu = dtoh.getNodeVar("tke")
    tke_cpu[belowBed] = fillFloat
    tke_var = dataTke.variables['turbulentKineticEner']
    tke_var[idxTime, :, :] = tke_cpu.T
    del tke_cpu

    mxl_cpu = dtoh.getNodeVar("mxl")
    mxl_cpu[belowBed] = fillFloat
    mxl_var = dataMxl.variables['mixingLength']
    mxl_var[idxTime, :, :] = mxl_cpu.T
    del mxl_cpu

    temp_cpu = dtoh.getNodeVar("temp")
    temp_cpu[belowBed] = fillFloat
    temp_var = dataTemp.variables['temperature']
    temp_var[idxTime, :, :] = temp_cpu.T
    del temp_cpu

    salt_cpu = dtoh.getNodeVar("salt")
    salt_cpu[belowBed] = fillFloat
    salt_var = dataSalt.variables['salinity']
    salt_var[idxTime, :, :] = salt_cpu.T
    del salt_cpu

    rho_cpu = dtoh.getNodeVar("rho")
    rho_cpu[belowBed] = fillFloat
    rho_var = dataRho.variables['waterDensity']
    rho_var[idxTime, :, :] = rho_cpu.T
    del rho_cpu

    # Side baroclinic force (m/s^2); Fortran iof_ana(7:8). dtoh shape: (2, nvrt, nSides).
    bcc = dtoh.getSideVar("bcc").copy()
    kbSide = dtoh.getSideVar("kb")
    belowBedSide = np.arange(nLayers, dtype=np.int32)[:, np.newaxis] < kbSide[np.newaxis, :]
    bcc[0][belowBedSide] = 0.0
    bcc[1][belowBedSide] = 0.0
    drySide = dtoh.getSideVar("isdry") != 0
    bcc[:, :, drySide] = 0.0
    dataBccX.variables['baroclinicForceX'][idxTime, :, :] = bcc[0].T
    dataBccY.variables['baroclinicForceY'][idxTime, :, :] = bcc[1].T
    del bcc, kbSide, belowBedSide, drySide

    time_var = dataC.variables['time']
    time_var[idxTime] = it*dt

    time_var = dataU.variables['time']
    time_var[idxTime] = it*dt

    time_var = dataV.variables['time']
    time_var[idxTime] = it*dt

    time_var = dataW.variables['time']
    time_var[idxTime] = it*dt

    time_var = dataZ.variables['time']
    time_var[idxTime] = it*dt

    time_var = dataWElem.variables['time']
    time_var[idxTime] = it*dt

    time_var = dataVisc.variables['time']
    time_var[idxTime] = it*dt

    time_var = dataTke.variables['time']
    time_var[idxTime] = it*dt

    time_var = dataMxl.variables['time']
    time_var[idxTime] = it*dt

    time_var = dataTemp.variables['time']
    time_var[idxTime] = it*dt

    time_var = dataSalt.variables['time']
    time_var[idxTime] = it*dt

    time_var = dataRho.variables['time']
    time_var[idxTime] = it*dt

    time_var = dataBccX.variables['time']
    time_var[idxTime] = it*dt

    time_var = dataBccY.variables['time']
    time_var[idxTime] = it*dt

    outputTime += time.perf_counter()


def getOutputTime():
    global outputTime
    return outputTime

def createNetCDFFileHeaders(fileNum, nNodes, nElements, nSides, nLayers, opt):
    """
    Create the NetCDF file "header", meaning the appropriate dimensions, variables, and attributes.
    The data variable is stored in the global variable data.
    """

    global dataC, dataU, dataV, dataW, dataZ, dataWElem, dataVisc, dataTke, dataMxl, dataTemp, dataSalt, dataRho, dataBccX, dataBccY
    
    filename = 'out2d_%i.nc' % fileNum
    filenameU = 'horizontalVelX_%i.nc' % fileNum
    filenameV = 'horizontalVelY_%i.nc' % fileNum
    filenameW = 'verticalVelocity_%i.nc' % fileNum
    filenameZ = 'zCoordinates_%i.nc' % fileNum
    filenameWElem = 'verticalVelAtElement_%i.nc' % fileNum
    filenameVisc = 'viscosity_%i.nc' % fileNum
    filenameTke = 'turbulentKineticEner_%i.nc' % fileNum
    filenameMxl = 'mixingLength_%i.nc' % fileNum
    filenameTemp = 'temperature_%i.nc' % fileNum
    filenameSalt = 'salinity_%i.nc' % fileNum
    filenameRho = 'waterDensity_%i.nc' % fileNum
    filenameBccX = 'baroclinicForceX_%i.nc' % fileNum
    filenameBccY = 'baroclinicForceY_%i.nc' % fileNum

    isGeographic = getattr(opt, "ics", 1) == 2

    # Create the directory if it doesn't exist
    os.makedirs(path, exist_ok=True)

    # Remove the file if it exists before creating the NetCDF file
    filepath = os.path.join(path, filename)
    if os.path.exists(filepath):
        os.remove(filepath)

    filepathU = os.path.join(path, filenameU)
    if os.path.exists(filepathU):
        os.remove(filepathU)

    filepathV = os.path.join(path, filenameV)
    if os.path.exists(filepathV):
        os.remove(filepathV)

    filepathW = os.path.join(path, filenameW)
    if os.path.exists(filepathW):
        os.remove(filepathW)

    filepathZ = os.path.join(path, filenameZ)
    if os.path.exists(filepathZ):
        os.remove(filepathZ)

    filepathWElem = os.path.join(path, filenameWElem)
    if os.path.exists(filepathWElem):
        os.remove(filepathWElem)

    filepathVisc = os.path.join(path, filenameVisc)
    if os.path.exists(filepathVisc):
        os.remove(filepathVisc)

    filepathTke = os.path.join(path, filenameTke)
    if os.path.exists(filepathTke):
        os.remove(filepathTke)

    filepathMxl = os.path.join(path, filenameMxl)
    if os.path.exists(filepathMxl):
        os.remove(filepathMxl)

    filepathTemp = os.path.join(path, filenameTemp)
    if os.path.exists(filepathTemp):
        os.remove(filepathTemp)

    filepathSalt = os.path.join(path, filenameSalt)
    if os.path.exists(filepathSalt):
        os.remove(filepathSalt)

    filepathRho = os.path.join(path, filenameRho)
    if os.path.exists(filepathRho):
        os.remove(filepathRho)

    filepathBccX = os.path.join(path, filenameBccX)
    if os.path.exists(filepathBccX):
        os.remove(filepathBccX)

    filepathBccY = os.path.join(path, filenameBccY)
    if os.path.exists(filepathBccY):
        os.remove(filepathBccY)

    # Create the NetCDF files
    dataC = nc.Dataset(filepath,  "w", format="NETCDF4")
    dataU = nc.Dataset(filepathU, "w", format="NETCDF4")
    dataV = nc.Dataset(filepathV, "w", format="NETCDF4")
    dataW = nc.Dataset(filepathW, "w", format="NETCDF4")
    dataZ = nc.Dataset(filepathZ, "w", format="NETCDF4")
    dataWElem = nc.Dataset(filepathWElem, "w", format="NETCDF4")
    dataVisc = nc.Dataset(filepathVisc, "w", format="NETCDF4")
    dataTke = nc.Dataset(filepathTke, "w", format="NETCDF4")
    dataMxl = nc.Dataset(filepathMxl, "w", format="NETCDF4")
    dataTemp = nc.Dataset(filepathTemp, "w", format="NETCDF4")
    dataSalt = nc.Dataset(filepathSalt, "w", format="NETCDF4")
    dataRho = nc.Dataset(filepathRho, "w", format="NETCDF4")
    dataBccX = nc.Dataset(filepathBccX, "w", format="NETCDF4")
    dataBccY = nc.Dataset(filepathBccY, "w", format="NETCDF4")
    
    # Add dimensions to the file
    for data in [dataC, dataU, dataV, dataW, dataZ, dataWElem, dataVisc, dataTke, dataMxl, dataTemp, dataSalt, dataRho, dataBccX, dataBccY]:
        data.createDimension('nSCHISM_hgrid_node',          nNodes)
        data.createDimension('nSCHISM_hgrid_face',          nElements)
        data.createDimension('nSCHISM_hgrid_edge',          nSides)
        data.createDimension('nMaxSCHISM_hgrid_face_nodes', 4)
        data.createDimension('nSCHISM_vgrid_layers',        nLayers)
        data.createDimension('one',                         1)
        data.createDimension('two',                         2)
        data.createDimension('time',                        None)

                # CF grid mapping variable for ics==2
        if getattr(opt, "ics", 1) > 1:
            crs_var = data.createVariable("crs", "i4", ("one",))
            crs_var.long_name = "Coordinate reference system (CRS) definition"
            crs_var.grid_mapping_name = "latitude_longitude"
            crs_var.longitude_of_prime_meridian = 0.0
            crs_var.semi_major_axis = 6378137.0
            crs_var.inverse_flattening = 298.257223563
            crs_var[:] = 0  # value is irrelevant; attributes carry the meaning

        # Add global attributes
        data.title = "GSCHISM Output File"
        data.institution = "VIMS"
        data.source = "GSCHISM Model"
        data.history = "Created by GSCHISM"
        data.references = "SCHISM documentation"
        data.comment = "Output from GSCHISM simulation"

        # Add coordinate system attributes
        data.Conventions = "CF-1.6"
        data.coordinate_system = "Cartesian"
        
        # # Add time attributes
        # data.time_coverage_start = "2023-01-01T00:00:00Z"
        # data.time_coverage_end = "2023-01-02T00:00:00Z"

        # Create variables
        # Time variable
        time_var = data.createVariable('time', 'f8', ('time',))
        time_var.i23d = cp.int32(0)

        
        # Format the base_date string
        time_var.base_date = f" {opt.start_year:4d} {opt.start_month:2d} {opt.start_day:2d} {opt.start_hour:8.2f} {opt.utc_start:8.2f}"
        time_var.units = f"seconds since {opt.start_year:04d}-{opt.start_month:02d}-{opt.start_day:02d}T{opt.start_hour:02.0f}:00:00+00"
        time_var.standard_name = "time"
        time_var.axis = "T"
    

    # Minimum depth
    min_depth_var = dataC.createVariable('minimum_depth', 'f8', ('one',))
    min_depth_var.units = "m"
    
    # SCHISM grid topology
    schism_grid_var = dataC.createVariable('SCHISM_hgrid', 'S1', ('one',))
    schism_grid_var.long_name = "Topology data of 2d unstructured mesh"
    schism_grid_var.topology_dimension = 2
    schism_grid_var.cf_role = "mesh_topology"
    schism_grid_var.node_coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    schism_grid_var.edge_coordinates = "SCHISM_hgrid_edge_x SCHISM_hgrid_edge_y"
    schism_grid_var.face_coordinates = "SCHISM_hgrid_face_x SCHISM_hgrid_face_y"
    schism_grid_var.edge_node_connectivity = "SCHISM_hgrid_edge_nodes"
    schism_grid_var.face_node_connectivity = "SCHISM_hgrid_face_nodes"
    
    # Node coordinates
    node_x_var = dataC.createVariable('SCHISM_hgrid_node_x', 'f8', ('nSCHISM_hgrid_node',))
    node_x_var.mesh = "SCHISM_hgrid"
    node_x_var.axis = "X"
    node_x_var.location = "node"
    if isGeographic:
        # Node coordinates are lon/lat
        node_x_var.units = "degree_E"
        node_x_var.standard_name = "longitude"

    else:
        # Node coordinates are projection meters
        node_x_var.units = "m"
        node_x_var.standard_name = "projection_x_coordinate"


    node_y_var = dataC.createVariable('SCHISM_hgrid_node_y', 'f8', ('nSCHISM_hgrid_node',))
    node_y_var.axis = "Y"
    node_y_var.location = "node"
    node_y_var.mesh = "SCHISM_hgrid"
    if isGeographic:
        node_y_var.units = "degree_N"
        node_y_var.standard_name = "latitude"
    else:
        node_y_var.units = "m"
        node_y_var.standard_name = "projection_y_coordinate"
    
    # Depth and bottom index
    depth_var = dataC.createVariable('depth', 'f4', ('nSCHISM_hgrid_node',))
    depth_var.units = "m"
    depth_var.axis = "Z"
    depth_var.positive = "down"
    depth_var.coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    depth_var.location = "node"
    depth_var.grid_mapping = "crs"
    depth_var.mesh = "SCHISM_hgrid"
    
    bottom_idx_var = dataC.createVariable('bottom_index_node', 'i4', ('nSCHISM_hgrid_node',))
    bottom_idx_var.coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    bottom_idx_var.location = "node"
    bottom_idx_var.grid_mapping = "crs"
    bottom_idx_var.mesh = "SCHISM_hgrid"
    
    # Face coordinates
    face_x_var = dataC.createVariable('SCHISM_hgrid_face_x', 'f8', ('nSCHISM_hgrid_face',))
    face_x_var.axis = "X"
    face_x_var.location = "face"
    face_x_var.mesh = "SCHISM_hgrid"

    if isGeographic:
        face_x_var.units = "degree_E"
        face_x_var.standard_name = "longitude"
    else:
        face_x_var.units = "m"
        face_x_var.standard_name = "projection_x_coordinate"

    face_y_var = dataC.createVariable('SCHISM_hgrid_face_y', 'f8', ('nSCHISM_hgrid_face',))
    face_y_var.axis = "Y"
    face_y_var.location = "face"
    face_y_var.mesh = "SCHISM_hgrid"

    if isGeographic:
        face_y_var.units = "degree_N"
        face_y_var.standard_name = "latitude"
    else:
        face_y_var.units = "m"
        face_y_var.standard_name = "projection_y_coordinate"
    
    # Edge coordinates
    edge_x_var = dataC.createVariable('SCHISM_hgrid_edge_x', 'f8', ('nSCHISM_hgrid_edge',))
    edge_x_var.axis = "X"
    edge_x_var.location = "edge"
    edge_x_var.mesh = "SCHISM_hgrid"

    if isGeographic:
        edge_x_var.units = "degree_E"
        edge_x_var.standard_name = "longitude"
    else:
        edge_x_var.units = "m"
        edge_x_var.standard_name = "projection_x_coordinate"

    edge_y_var = dataC.createVariable('SCHISM_hgrid_edge_y', 'f8', ('nSCHISM_hgrid_edge',))
    edge_y_var.axis = "Y"
    edge_y_var.location = "edge"
    edge_y_var.mesh = "SCHISM_hgrid"

    if isGeographic:
        edge_y_var.units = "degree_N"
        edge_y_var.standard_name = "latitude"
    else:
        edge_y_var.units = "m"
        edge_y_var.standard_name = "projection_y_coordinate"
    
    # Connectivity arrays
    face_nodes_var = dataC.createVariable('SCHISM_hgrid_face_nodes', 'i4', ('nSCHISM_hgrid_face', 'nMaxSCHISM_hgrid_face_nodes'), fill_value=-1, **paramsCompression)
    face_nodes_var.start_index = 1
    face_nodes_var.cf_role = "face_node_connectivity"
    
    edge_nodes_var = dataC.createVariable('SCHISM_hgrid_edge_nodes', 'i4', ('nSCHISM_hgrid_edge', 'two'), fill_value=-1, **paramsCompression)
    edge_nodes_var.start_index = 1
    edge_nodes_var.cf_role = "edge_node_connectivity"
    
    # Time-dependent variables
    dry_flag_node_var = dataC.createVariable('dryFlagNode', 'f4', ('time', 'nSCHISM_hgrid_node'), **paramsCompression)
    dry_flag_node_var.i23d = cp.int32(1)
    dry_flag_node_var.coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    dry_flag_node_var.location = "node"
    dry_flag_node_var.grid_mapping = "crs"
    dry_flag_node_var.mesh = "SCHISM_hgrid"
    
    elevation_var = dataC.createVariable('elevation', 'f4', ('time', 'nSCHISM_hgrid_node'), chunksizes=(1,nNodes), **paramsCompression)
    elevation_var.i23d = cp.int32(1)
    elevation_var.coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    elevation_var.location = "node"
    elevation_var.grid_mapping = "crs"
    elevation_var.mesh = "SCHISM_hgrid"
    
    wind_speed_x_var = dataC.createVariable('windSpeedX', 'f4', ('time', 'nSCHISM_hgrid_node'), chunksizes=(1,nNodes), **paramsCompression)
    wind_speed_x_var.i23d = cp.int32(1)
    wind_speed_x_var.coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    wind_speed_x_var.location = "node"
    wind_speed_x_var.grid_mapping = "crs"
    wind_speed_x_var.mesh = "SCHISM_hgrid"
    
    wind_speed_y_var = dataC.createVariable('windSpeedY', 'f4', ('time', 'nSCHISM_hgrid_node'), chunksizes=(1,nNodes), **paramsCompression)
    wind_speed_y_var.i23d = cp.int32(1)
    wind_speed_y_var.coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    wind_speed_y_var.location = "node"
    wind_speed_y_var.grid_mapping = "crs"
    wind_speed_y_var.mesh = "SCHISM_hgrid"
    
    dry_flag_element_var = dataC.createVariable('dryFlagElement', 'f4', ('time', 'nSCHISM_hgrid_face'), chunksizes=(1,nElements), **paramsCompression)
    dry_flag_element_var.i23d = cp.int32(4)
    dry_flag_element_var.coordinates = "SCHISM_hgrid_face_x SCHISM_hgrid_face_y"
    dry_flag_element_var.location = "face"
    dry_flag_element_var.grid_mapping = "crs"
    dry_flag_element_var.mesh = "SCHISM_hgrid"
    
    dry_flag_side_var = dataC.createVariable('dryFlagSide', 'f4', ('time', 'nSCHISM_hgrid_edge'), chunksizes=(1,nSides), **paramsCompression)
    dry_flag_side_var.i23d = cp.int32(7)
    dry_flag_side_var.coordinates = "SCHISM_hgrid_edge_x SCHISM_hgrid_edge_y"
    dry_flag_side_var.location = "edge"
    dry_flag_side_var.grid_mapping = "crs"
    dry_flag_side_var.mesh = "SCHISM_hgrid"


    horizontalVelX = dataU.createVariable('horizontalVelX', 'f4', ('time', 'nSCHISM_hgrid_node', 'nSCHISM_vgrid_layers'), chunksizes=(1,nNodes,nLayers), **paramsCompression)
    horizontalVelX.i23d = cp.int32(2)
    horizontalVelX.coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    horizontalVelX.location = "node"
    horizontalVelX.grid_mapping = "crs"
    horizontalVelX.mesh = "SCHISM_hgrid" 
    horizontalVelX.missing_value = fillFloat

    horizontalVelY = dataV.createVariable('horizontalVelY', 'f4', ('time', 'nSCHISM_hgrid_node', 'nSCHISM_vgrid_layers'), chunksizes=(1,nNodes,nLayers), **paramsCompression)
    horizontalVelY.i23d = cp.int32(2)
    horizontalVelY.coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    horizontalVelY.location = "node"
    horizontalVelY.grid_mapping = "crs"
    horizontalVelY.mesh = "SCHISM_hgrid"    
    horizontalVelY.missing_value = fillFloat

    verticalVel = dataW.createVariable('verticalVelocity', 'f4', ('time', 'nSCHISM_hgrid_node', 'nSCHISM_vgrid_layers'), chunksizes=(1,nNodes,nLayers), **paramsCompression)
    verticalVel.i23d = cp.int32(2)
    verticalVel.coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    verticalVel.location = "node"
    verticalVel.grid_mapping = "crs"
    verticalVel.mesh = "SCHISM_hgrid" 
    verticalVel.missing_value = fillFloat


    verticalVelAtElement = dataWElem.createVariable(
        'verticalVelAtElement', 'f4',
        ('time', 'nSCHISM_hgrid_face', 'nSCHISM_vgrid_layers'),
        chunksizes=(1, nElements, nLayers),
        **paramsCompression,
    )
    verticalVelAtElement.i23d = cp.int32(5)   # face, 3D (your spec)
    verticalVelAtElement.coordinates = "SCHISM_hgrid_face_x SCHISM_hgrid_face_y"
    verticalVelAtElement.location = "face"
    verticalVelAtElement.grid_mapping = "crs"
    verticalVelAtElement.mesh = "SCHISM_hgrid"
    verticalVelAtElement.missing_value = fillFloat

    # Add zCoordinates variable to dataZ file
    zCoordinates = dataZ.createVariable('zCoordinates', 'f4', ('time', 'nSCHISM_hgrid_node', 'nSCHISM_vgrid_layers'))
    zCoordinates.i23d = cp.int32(2)
    zCoordinates.missing_value = fillFloat
    zCoordinates.coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    zCoordinates.location = "node"
    zCoordinates.grid_mapping = "crs"
    zCoordinates.mesh = "SCHISM_hgrid"

    viscosity = dataVisc.createVariable(
        'viscosity', 'f4',
        ('time', 'nSCHISM_hgrid_node', 'nSCHISM_vgrid_layers'),
        chunksizes=(1, nNodes, nLayers),
        **paramsCompression,
    )
    viscosity.i23d = cp.int32(2)
    viscosity.coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    viscosity.location = "node"
    viscosity.grid_mapping = "crs"
    viscosity.mesh = "SCHISM_hgrid"
    viscosity.missing_value = fillFloat

    turbulentKineticEner = dataTke.createVariable(
        'turbulentKineticEner', 'f4',
        ('time', 'nSCHISM_hgrid_node', 'nSCHISM_vgrid_layers'),
        chunksizes=(1, nNodes, nLayers),
        **paramsCompression,
    )
    turbulentKineticEner.i23d = cp.int32(2)
    turbulentKineticEner.coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    turbulentKineticEner.location = "node"
    turbulentKineticEner.grid_mapping = "crs"
    turbulentKineticEner.mesh = "SCHISM_hgrid"
    turbulentKineticEner.missing_value = fillFloat

    mixingLength = dataMxl.createVariable(
        'mixingLength', 'f4',
        ('time', 'nSCHISM_hgrid_node', 'nSCHISM_vgrid_layers'),
        chunksizes=(1, nNodes, nLayers),
        **paramsCompression,
    )
    mixingLength.i23d = cp.int32(2)
    mixingLength.coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    mixingLength.location = "node"
    mixingLength.grid_mapping = "crs"
    mixingLength.mesh = "SCHISM_hgrid"
    mixingLength.missing_value = fillFloat

    temperature = dataTemp.createVariable(
        'temperature', 'f4',
        ('time', 'nSCHISM_hgrid_node', 'nSCHISM_vgrid_layers'),
        chunksizes=(1, nNodes, nLayers),
        **paramsCompression,
    )
    temperature.i23d = cp.int32(2)
    temperature.coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    temperature.location = "node"
    temperature.grid_mapping = "crs"
    temperature.mesh = "SCHISM_hgrid"
    temperature.missing_value = fillFloat

    salinity = dataSalt.createVariable(
        'salinity', 'f4',
        ('time', 'nSCHISM_hgrid_node', 'nSCHISM_vgrid_layers'),
        chunksizes=(1, nNodes, nLayers),
        **paramsCompression,
    )
    salinity.i23d = cp.int32(2)
    salinity.coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    salinity.location = "node"
    salinity.grid_mapping = "crs"
    salinity.mesh = "SCHISM_hgrid"
    salinity.missing_value = fillFloat

    waterDensity = dataRho.createVariable(
        'waterDensity', 'f4',
        ('time', 'nSCHISM_hgrid_node', 'nSCHISM_vgrid_layers'),
        chunksizes=(1, nNodes, nLayers),
        **paramsCompression,
    )
    waterDensity.i23d = cp.int32(2)
    waterDensity.coordinates = "SCHISM_hgrid_node_x SCHISM_hgrid_node_y"
    waterDensity.location = "node"
    waterDensity.grid_mapping = "crs"
    waterDensity.mesh = "SCHISM_hgrid"
    waterDensity.missing_value = fillFloat

    # 3D side: -g/rho0 * int_z^eta drho/dx|dy dz (Fortran iof_ana 7/8, i23d=8)
    baroclinicForceX = dataBccX.createVariable(
        'baroclinicForceX', 'f4',
        ('time', 'nSCHISM_hgrid_edge', 'nSCHISM_vgrid_layers'),
        chunksizes=(1, nSides, nLayers),
        **paramsCompression,
    )
    baroclinicForceX.i23d = cp.int32(8)
    baroclinicForceX.coordinates = "SCHISM_hgrid_edge_x SCHISM_hgrid_edge_y"
    baroclinicForceX.location = "edge"
    baroclinicForceX.mesh = "SCHISM_hgrid"
    baroclinicForceX.missing_value = fillFloat

    baroclinicForceY = dataBccY.createVariable(
        'baroclinicForceY', 'f4',
        ('time', 'nSCHISM_hgrid_edge', 'nSCHISM_vgrid_layers'),
        chunksizes=(1, nSides, nLayers),
        **paramsCompression,
    )
    baroclinicForceY.i23d = cp.int32(8)
    baroclinicForceY.coordinates = "SCHISM_hgrid_edge_x SCHISM_hgrid_edge_y"
    baroclinicForceY.location = "edge"
    baroclinicForceY.mesh = "SCHISM_hgrid"
    baroclinicForceY.missing_value = fillFloat

    
    return dataC, dataU, dataV, dataW, dataZ, dataWElem, dataVisc, dataTke, dataMxl, dataTemp, dataSalt, dataRho, dataBccX, dataBccY
