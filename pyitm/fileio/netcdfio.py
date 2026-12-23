#!/usr/bin/env python3

import os
from datetime import datetime
from struct import unpack
import numpy as np
from pyitm.fileio import util
from pyitm.fileio import variables
from pyitm.general import time_conversion as tc
from pyitm.modeldata import utils as mutils

from netCDF4 import Dataset

def check_whether_ipe(filename):

    state = False

    with Dataset(filename, 'r') as ncfile:
        # Process header information: nlons, nlats, nalts, nblocks
        if (('x01' in ncfile.dimensions) and \
            ('x02' in ncfile.dimensions) and \
            ('x03' in ncfile.dimensions)):
            state = True
    ncfile.close

    return state

def check_whether_aether(filename):

    state = False

    with Dataset(filename, 'r') as ncfile:
        # Process header information: nlons, nlats, nalts, nblocks
        if (('lon' in ncfile.dimensions) and \
            ('lat' in ncfile.dimensions) and \
            ('z' in ncfile.dimensions)):
            state = True
    ncfile.close
    return state

class DataArray(np.ndarray):
    def __new__(cls, input_array, attrs={}):
        obj = np.asarray(input_array).view(cls)
        obj.attrs = attrs
        return obj

    def __array__(self, dtype=None, copy=False):
        return np.array(self.view(np.ndarray), dtype=dtype, copy=copy)

    def __array_finalize__(self, obj):
        if obj is None:
            return
        self.attrs = getattr(obj, 'attrs', {
            'units': None,
            'long_name': None
        })


def read_nc_times(ncfile, verbose=False):
    """Convert a file's time variable to datetimes, handling
    "[seconds/minutes/hours/days] since [date [time]]" units.
    """
    time_var = ncfile.variables['time']
    units = getattr(time_var, 'units', '')
    t0 = datetime(1965, 1, 1)
    scale = 1.0
    if 'since' in units:
        head, t0_str = [s.strip() for s in units.split('since', 1)]
        scale = {'days': 86400.0, 'hours': 3600.0,
                 'minutes': 60.0, 'seconds': 1.0}.get(head.lower(), 1.0)
        for fmt in ('%Y-%m-%d %H:%M:%S', '%Y-%m-%d'):
            try:
                t0 = datetime.strptime(t0_str, fmt)
                break
            except ValueError:
                continue
        else:
            raise ValueError(f"Unrecognized time units: {units}")
        if verbose:
            print('   -> Time conversion using t0 = ', t0)
    return tc.epoch_to_datetime(time_var[:] * scale, t0=t0)


def read_netcdf_inventory(filelist, verbose = False):
    """Summarize netcdf files without reading any data.

    Returns a dict with:
        filenames - the (normalized) filelist
        times - global sorted list of datetimes across all files
        ifile, ilocal - for each global time, which file and which time
            index within that file it comes from
        ntimes - len(times)
        varinfo - per-variable dict: dims, shape, dtype, units, longname,
            hastime, nbytes (bytes on disk for one time)
        groups - data variables grouped by their dims minus time;
            variables named after a dimension are coordinates and excluded
    """

    filelist = util.any_to_filelist(filelist)

    varinfo = {}
    groups = {}
    entries = []
    for iFile, filename in enumerate(filelist):
        with Dataset(filename, 'r') as ncfile:
            if 'time' not in ncfile.variables:
                raise ValueError(f"no time variable in {filename}")
            for iLocal, t in enumerate(read_nc_times(ncfile)):
                entries.append((t, iFile, iLocal))
            if iFile > 0:
                continue
            for name, var in ncfile.variables.items():
                dims = var.dimensions
                spatial = tuple(d for d in dims if d != 'time')
                nPoints = int(np.prod([len(ncfile.dimensions[d])
                                       for d in spatial], dtype = np.int64))
                varinfo[name] = {'dims': dims,
                                 'shape': var.shape,
                                 'dtype': str(var.dtype),
                                 'units': getattr(var, 'units', ''),
                                 'longname': getattr(var, 'long_name', name),
                                 'hastime': 'time' in dims,
                                 'nbytes': nPoints * var.dtype.itemsize}
                if name not in ncfile.dimensions:
                    groups.setdefault(spatial, []).append(name)

    entries.sort(key = lambda e: (e[0], e[1], e[2]))
    inventory = {'filenames': filelist,
                 'times': [e[0] for e in entries],
                 'ifile': np.array([e[1] for e in entries]),
                 'ilocal': np.array([e[2] for e in entries]),
                 'ntimes': len(entries),
                 'varinfo': varinfo,
                 'groups': groups}

    if verbose:
        print(f' -> Inventory: {len(filelist)} files, {len(entries)} times, '
              f'{len(varinfo)} variables')
        for sig, names in groups.items():
            print('   -> vars on', sig if sig else '(scalar)', ':', names)

    return inventory


def estimate_read_size(inventory, varlist = None, nTimes = None):
    """Estimated bytes on disk to read varlist over nTimes times."""
    if varlist is None or varlist == [-1]:
        varlist = [v for names in inventory['groups'].values() for v in names]
    if nTimes is None:
        nTimes = inventory['ntimes']
    return sum(inventory['varinfo'][v]['nbytes'] for v in varlist) * nTimes


def check_signature_groups(inventory, varlist):
    """Refuse to read variables together when they live on different grids.

    Two dim signatures (dims minus time) are compatible when one is a
    subset of the other (e.g. TEC on (lat, lon) with Tn on (lon, lat, z)).
    """
    sigs = {}
    for var in varlist:
        dims = inventory['varinfo'][var]['dims']
        sig = tuple(d for d in dims if d != 'time')
        sigs.setdefault(sig, []).append(var)

    maximal = [s for s in sigs
               if not any(set(s) < set(t) for t in sigs)]
    if len(maximal) > 1:
        lines = [f"   {s} : {sigs[s]}" for s in sigs]
        raise ValueError("Variables are on different grids and cannot be "
                         "read together.\nPick var(s) from one group:\n" +
                         '\n'.join(lines))


# netcdf dimension names for PyITM's (lon, lat, alt) axes. mlon/mlat are
# the magnetic grid (GITM 2DMEL)
_XYZ_DIMS = (('lon', 'mlon'), ('lat', 'mlat'), ('z',))


def _xyz_axis(dim):
    for iAxis, names in enumerate(_XYZ_DIMS):
        if dim in names:
            return iAxis
    return None


def _grid_dims(ncfile):
    """(nlons, nlats, nalts) from the file. 2D files have no 'z' -> nalts=1.
    """
    sizes = []
    for names in _XYZ_DIMS:
        found = [d for d in names if d in ncfile.dimensions]
        sizes.append(len(ncfile.dimensions[found[0]]) if found else None)
    if sizes[0] is None or sizes[1] is None:
        raise KeyError('netcdf file has no lon/mlon or lat/mlat dimension: '
                       + str(list(ncfile.dimensions)))
    return sizes[0], sizes[1], sizes[2] or 1


def _to_xyz(val, dims):
    """Reorder val, whose axes are named by dims (no time), to
    (lon, lat, alt). Missing axes get length 1, so a 2D var comes back
    (lon, lat, 1) and a 1D lon coordinate (lon, 1, 1). Arrays with any
    other dimension (e.g. Aether's block) are returned unchanged."""
    axes = [_xyz_axis(d) for d in dims]
    if None in axes or len(set(axes)) != len(axes):
        return val
    val = np.transpose(val, np.argsort(axes))
    for iAxis in range(3):
        if iAxis not in axes:
            val = np.expand_dims(val, iAxis)
    return val


def _read_coord(ncfile, names, iLocal, shape):
    """The first of names in the file, at time iLocal, broadcast to a
    (lon, lat, alt) array of shape. Values in m are converted to km.
    Returns None if none of names is in the file."""
    for name in names:
        if name not in ncfile.variables:
            continue
        v = ncfile.variables[name]
        val = v[iLocal, ...] if 'time' in v.dimensions else v[:]
        val = np.asarray(val, dtype = float)
        if getattr(v, 'units', '') == 'm':
            val = val / 1000.0
        val = _to_xyz(val, [d for d in v.dimensions if d != 'time'])
        return np.broadcast_to(val, shape).copy()
    return None


def read_netcdf_one_file(filename, file_vars = None, verbose = False):
    """Read all data from an Aether netcdf file.

    Parameters
    ----------
    filename : str
        A netCDF filename
    file_vars : list or NoneType
        List of desired variable neames to read, or None to read all
        (default=None)

    Returns
    -------
    data : dict
        A dictionary containing all data from the netCDF file, including:
        filename - filename of file containing header data
        nlons - number of longitude grids per block
        nlats - number of latitude grids per block
        nalts - number of altitude grids per block
        nblocks - number of blocks in file
        vars - list of data variable names
        time - datetime for time of file
        isEnsemble - if true, stores ensembleNumber and ensembleMembers
        The dictionary also contains a read_routines.DataArray keyed to the
        corresponding variable name. Each DataArray carries both the variable's
        data from the netCDF file and the variable's corresponding attributes.

    Raises
    --------
    IOError
        If the input file does not exist
    KeyError
        If any expected dimensions of the input netCDF file are not present

    Notes
    -----
    This routine only works with blocked Aether netCDF files.

    """

    # Checks for file existence
    if not os.path.isfile(filename):
        raise IOError(f"unknown aether netCDF blocked file: {filename}")

    # NOTE: Includes header information for easy access until
    #       updated package structure is confirmed
    # Initialize data dict with defaults (will remove these defaults later)
    data = {'filename': filename,
            'units': {},
            'long_name': None}
    
    if verbose:
        print('-> Reading netcdf : ', filename, ' --> Vars : ', file_vars)

    with Dataset(filename, 'r') as ncfile:
        # Process header information: nlons, nlats, nalts, nblocks
        data['nlons'], data['nlats'], data['nalts'] = _grid_dims(ncfile)
        try:
            data['nblocks'] = len(ncfile.dimensions['block'])
        except:
            data['nblocks'] = 0
            
        # Included for compatibility
        data['vars'] = [var for var in ncfile.variables.keys()
                        if file_vars is None or var in file_vars]

        for dim in ['lon', 'lat', 'z']:
            if dim not in data['vars']:
                data['vars'].append(dim)

        # Fetch requested variable data
        for key in data['vars']:
            if verbose:
                print('   -> Reading variable : ', key)
            try:
                var = ncfile.variables[key]  # key is var name
                data[key] = DataArray(var[:], var.__dict__)
                data['units'][key] = var.units if 'units' in var.__dict__ else ''
            except KeyError:
                if key =='z':
                    data[key] = DataArray(np.array([100]), )
                    data['units'][key] = 'km'
                else:
                    raise 

        data['times'] = read_nc_times(ncfile, verbose=verbose)

        try:
            data['isEnsemble'] = True if ncfile.isEnsemble == "True" else False
        except:
            data['isEnsemble'] = False
        if data['isEnsemble']:
            data['ensembleNumber'] = int(ncfile.ensembleNumber)
            data['ensembleMembers'] = int(ncfile.ensembleMembers)
            
    return data


def read_netcdf_one_header(filename):
    """Read all keys and such from netcdf file

    Parameters
    ----------
    filename : str
        An Aether netCDF filename
    file_vars : list or NoneType
        List of desired variable neames to read, or None to read all
        (default=None)

    Returns
    -------
    data : dict
        A dictionary containing all data from the netCDF file, including:
        filename - filename of file containing header data
        nlons - number of longitude grids per block
        nlats - number of latitude grids per block
        nalts - number of altitude grids per block
        nblocks - number of blocks in file
        vars - list of data variable names
        times - datetime for time of file
        isEnsemble - if true, stores ensembleNumber and ensembleMembers
        The dictionary also contains a read_routines.DataArray keyed to the
        corresponding variable name. Each DataArray carries both the variable's
        data from the netCDF file and the variable's corresponding attributes.

    Raises
    --------
    IOError
        If the input file does not exist
    KeyError
        If any expected dimensions of the input netCDF file are not present

    Notes
    -----
    This routine only works with blocked Aether netCDF files.

    """

    # Checks for file existence
    if not os.path.isfile(filename):
        raise IOError(f"unknown aether netCDF blocked file: {filename}")

    # NOTE: Includes header information for easy access until
    #       updated package structure is confirmed
    # Initialize data dict with defaults (will remove these defaults later)
    data = {'filename': filename}

    with Dataset(filename, 'r') as ncfile:
        # Process header information: nlons, nlats, nalts, nblocks
        data['nlons'], data['nlats'], data['nalts'] = _grid_dims(ncfile)
        try:
            data['nblocks'] = len(ncfile.dimensions['block'])
        except:
            data['nblocks'] = 0
            
        # Included for compatibility
        data['vars'] = []
        data['longname'] = []
        data['units'] = []
        data['gitm_name'] = []
        for key in ncfile.variables.keys():
            # Only store variables that have at least 2 dimensions (exclude time!)
            if (len(ncfile.variables[key].shape) > 1): 
                data['vars'].append(key)
                # GITM netcdf keeps the original GITM name in 'gitm_name'
                # (netcdf names are sanitised, e.g. O3P for [O(3P)]); use the
                # same space-stripped form as the binary headers.
                data['gitm_name'].append(
                    str(getattr(ncfile.variables[key], 'gitm_name',
                                key)).replace(' ', ''))
                if hasattr(ncfile.variables[key], 'units'):
                    data['units'].append(getattr(ncfile.variables[key], 'units'))
                else:
                    data['units'].append('')
                if hasattr(ncfile.variables[key], 'long_name'):
                    data['longname'].append(getattr(ncfile.variables[key],
                                                'long_name'))
                else:
                    data['longname'].append(key)
        data['nvars'] = len(data['vars'])

        data['times'] = read_nc_times(ncfile)

        try:
            data['isEnsemble'] = True if ncfile.isEnsemble == "True" else False
        except:
            data['isEnsemble'] = False
        if data['isEnsemble']:
            data['ensembleNumber'] = int(ncfile.ensembleNumber)
            data['ensembleMembers'] = int(ncfile.ensembleMembers)

    data['shortname'] = variables.get_short_names(data['gitm_name'])
    
    return data


# -----------------------------------------------------------------------------
# This reads in a series of vars / files and returns the 3D information
#-----------------------------------------------------------------------------

def read_netcdf_all_files(filelist, varlist=[-1], verbose=False,
                          start=None, stop=None, time=None, step=None):

    filelist = util.any_to_filelist(filelist)

    # Get the prefixes for all entries in filelist;
    prefixes = np.unique([file.split('/')[-1].split('_')[0] \
                          for file in filelist])
    if len(prefixes) > 1: # make sure there is only one output type.
        raise ValueError("Multiple output types cannot be read by this " +
                         "function.\n\tProvided: " + str(prefixes))

    inventory = read_netcdf_inventory(filelist, verbose=verbose)
    header = read_netcdf_one_header(filelist[0])

    if varlist != [-1]:
       nVars = len(varlist)
    else: # varlist=[-1] means we read in all variables
        varlist = header['vars']
        nVars = len(varlist)
    check_signature_groups(inventory, varlist)

    # resolve start/stop/time against the global time index so only the
    # selected times are read from disk
    if start is None and stop is None and time is None and step is None:
        iSelected = np.arange(inventory['ntimes'])
    else:
        iSelected = mutils.resolve_time_indices(inventory['times'],
                                                start, stop, time, step)
    nTimes = len(iSelected)
    allTimes = [inventory['times'][i] for i in iSelected]

    if verbose:
        est = estimate_read_size(inventory, varlist, nTimes)
        print(' -> Reading %d vars x %d times, ~%.1f MB' %
              (nVars, nTimes, est / 1e6))

    nBlocks = header['nblocks']
    nLons = header['nlons']
    nLats = header['nlats']
    nAlts = header['nalts']

    # Make output holder! its shape is conditional. Order of axis:
    # nTimes, nVars, nBlocks, nLons, nLats, nAlts
    # If nBlocks==1, it's squeezed. Same for nVars (like gitmio)
    out_shape = []
    out_shape.append(nTimes)
    if nVars > 1:
        out_shape.append(nVars)
    if nBlocks > 1:
        out_shape.append(nBlocks)
    out_shape.append(nLons)
    out_shape.append(nLats)
    out_shape.append(nAlts)

    allData = np.zeros(out_shape)

    nSpatialDims = len(out_shape) - 2 if nVars > 1 else len(out_shape) - 1
    ncfile = None
    iOpen = -1
    for iOut, i in enumerate(iSelected):
        iFile = inventory['ifile'][i]
        if iFile != iOpen:
            if ncfile is not None:
                ncfile.close()
            if verbose:
                print('-> Reading netcdf : ', filelist[iFile],
                      ' --> Vars : ', varlist)
            ncfile = Dataset(filelist[iFile], 'r')
            iOpen = iFile
        iLocal = inventory['ilocal'][i]
        for iVar, var in enumerate(varlist):
            v = ncfile.variables[var]
            # some files have no time axis on the variables
            val = v[iLocal, ...] if 'time' in v.dimensions else v[:]
            # GITM native files are (z, lat, lon), pGITM's are (lon, lat, z)
            val = _to_xyz(val, [d for d in v.dimensions if d != 'time'])
            # a subset signature (e.g. 2D var in a 3D file) fills all alts
            if val.ndim < nSpatialDims:
                val = val[..., np.newaxis]
            if (nVars == 1):
                allData[iOut, ...] = val
            else:
                allData[iOut, iVar, ...] = val

    if (nBlocks == 0):
        # (lon, lat, alt) coordinates in degrees and km, like gitmio.
        # pGITM's Lon/Lat/Alt are skipped: Alt is in m with no units.
        shape = (nLons, nLats, nAlts)
        lons = _read_coord(ncfile, ['Longitude', 'lon', 'mlon'], iLocal,
                           shape)
        lats = _read_coord(ncfile, ['Latitude', 'lat', 'mlat'], iLocal,
                           shape)
        alts = _read_coord(ncfile, ['Altitude', 'z'], iLocal, shape)
        if alts is None:
            alts = np.full(shape, 100.0)
        ncfile.close()
    else:
        # Supported names for x-dimension are (Longitude / mlon / lon)
        if 'Longitude' in ncfile.variables:
            xvar = 'Longitude'
        elif 'mlon' in ncfile.variables:
            xvar = 'mlon'
        else:
            xvar='lon'
        lons = np.asarray(ncfile.variables[xvar][:])

        if 'Latitude' in ncfile.variables:
            yvar = 'Latitude'
        elif 'mlat' in ncfile.variables:
            yvar = 'mlat'
        else:
            yvar='lat'
        lats = np.asarray(ncfile.variables[yvar][:])

        if 'Altitude' in ncfile.variables:
            alts = np.asarray(ncfile.variables['Altitude'][:])
        elif 'z' in ncfile.variables:
            alts = np.asarray(ncfile.variables['z'][:])
        else:
            alts = np.array([100])
        ncfile.close()

        # Coordinates may already be multi-dimensional (blocked grids store per-point values).
        # Only meshgrid when all three are 1D coordinate vectors.
        if lons.ndim == 1 and lats.ndim == 1 and alts.ndim == 1:
            lons, lats, alts = np.meshgrid(lons, lats, alts, indexing='ij')
    vars = []
    for var in varlist:
        vars.append(var)
    # map netcdf names back to GITM names so short/long names resolve
    gname = dict(zip(header['vars'], header['gitm_name']))
    gvars = [gname.get(v, v) for v in vars]
    # Label with the file's own units (values are never rescaled), falling
    # back to variables.csv. The file's long_name is only used when
    # variables.csv doesn't have it, for consistency!
    funits = dict(zip(header['vars'], header['units']))
    flong = dict(zip(header['vars'], header['longname']))
    units = [funits.get(v, '') or variables.get_unit(g)
             for v, g in zip(vars, gvars)]
    flongs = [flong.get(v) if flong.get(v) != v else None for v in vars]

    data = {'times': allTimes,
            'data': allData,
            'vars': vars,
            'shortname': variables.get_short_names(gvars), \
            'longname': variables.get_long_names(gvars, units, flongs), \
            'units': units, \
            'lons': lons,
            'lats': lats,
            'alts': alts,
            'ntimes': nTimes,
            'nvars': nVars,
            'nblocks' : nBlocks,
            'nlons' : nLons,
            'nlats': nLats,
            'nalts': nAlts}
    return data


