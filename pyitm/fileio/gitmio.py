#!/usr/bin/env python3

import os, glob, csv
from datetime import datetime
from functools import lru_cache
from struct import unpack
import numpy as np
from pyitm.fileio import util, variables, logfile
from scipy.io import FortranFile

#-----------------------------------------------------------------------------
# Units. Labels follow the units GITM writes; values are never rescaled.
# A run writes them to output_schema.csv next to its .bin files. For runs
# without one, these are GITM's .bin units where variables.csv differs
# (other than in spelling).
#-----------------------------------------------------------------------------

_GITM_BIN_UNITS = {
    'Longitude': 'rad', 'Latitude': 'rad', 'Altitude': 'm',
    'GeoLon': 'rad', 'GeoLat': 'rad',
    'SZA': 'rad', 'SolarZenithAngle': 'rad',
    'B.F.East': 'T', 'B.F.North': 'T', 'B.F.Vertical': 'T',
    'B.F.Magnitude': 'T',
    'E.F.East': 'V/m', 'E.F.North': 'V/m', 'E.F.Vertical': 'V/m',
    'E.F.Magnitude': 'V/m',
}


@lru_cache(maxsize=8)
def _read_output_schema(path, mtime):
    """{(type, name): units} from a GITM output_schema.csv, names with
    spaces removed (as in .bin headers). mtime only keys the cache."""
    schema = {}
    with open(path, newline='') as f:
        rows = csv.reader(line for line in f if not line.startswith('#'))
        next(rows, None)  # type,variable,units,long_name
        for row in rows:
            if len(row) >= 3:
                schema[(row[0], row[1].replace(' ', ''))] = row[2]
    return schema


def get_gitm_units(filename, names):
    """GITM's units for the .bin variables names in filename.

    Taken from output_schema.csv in the file's directory (keyed on the
    output type, the filename prefix), then _GITM_BIN_UNITS, then
    variables.csv.
    """
    path = os.path.join(os.path.dirname(os.path.abspath(filename)),
                        'output_schema.csv')
    try:
        schema = _read_output_schema(path, os.path.getmtime(path))
    except (OSError, csv.Error):
        schema = {}
    ftype = os.path.basename(filename).split('_')[0]
    return [schema.get((ftype, n)) or _GITM_BIN_UNITS.get(n)
            or variables.get_unit(n) for n in names]

#-----------------------------------------------------------------------------

def read_gitm_single_header(file, verbose=True):
    r""" Grab ancillary information from the GITM file

    Parameters
    ----------
    file - (str/path) name of the file to read and get header from
    verbose - (bool) enable verbose outputs? True by default.

    Returns
    -------
    header: A dictionary containing information about the netcdf file, such
            as nLons, nLons, nAlts, nVars, variable names, time(s)

    Notes
    -----
    - This is a wrapper for read_gitm_headers that will read a single header file

    """
    
    # check if file exists. If yes, just read. if not, attempt to parse
    if os.path.exists(file):
        filename = file
    else:
        filename = util.any_to_filelist(file) # This is a list
        if len(filename) > 1:
            print("Received multiple headers! Only reading the first!!")
        filename = filename[0]

    header = read_gitm_headers(filename, verbose=verbose)

    return header

#-----------------------------------------------------------------------------


def read_gitm_headers(input_files='./3DALL*.bin', verbose=False):
    r""" Grab ancillary information from GITM output files

    Parameters
    ----------
    input_files: (str or list-like) - pattern to glob or list of files to read.
        Default './3DALL*.bin', so only looks in `pwd`
        - Examples: 
            -> "/path/to/GITM/run/data/3DALL*.bin"
            -> "/path/to/GITM/run/data/3DALL" 
            -> ["/path/to/GITM/run/data/3DALL_t110926_000000.bin", 
                "/path/to/GITM/run/data/3DALL_t110926_001000.bin", 
                "/path/to/GITM/run/data/3DALL_t110926_002000.bin"]

    Returns
    -------
    header: A dictionary containing information about the netcdf file, such
            as nLons, nLons, nAlts, nVars, variable names, time(s)

    """

    filelist = util.any_to_filelist(input_files)

    # sanity check to make sure some files exist:
    if verbose:
        print("  -> Found ", len(filelist), "files")
    
    header = {"ntimes": len(filelist), \
              "version": 0.1, #TODO
              "nlons": 0, \
              "nlats": 0, \
              "nalts": 0, \
              "nblocks": 0, \
              "nvars": 0, \
              "vars": [], \
              "shortname": [], \
              "longname": [], \
              "times": [], \
              "filename": [] }

    for file in filelist:

        header["filename"].append(file)

        f=open(file, 'rb')

        # This is all reading header stuff:

        endChar='>'
        rawRecLen=f.read(4)
        recLen=(unpack(endChar+'l',rawRecLen))[0]
        if (recLen>10000)or(recLen<0):
            # Ridiculous record length implies wrong endian.
            endChar='<'
            recLen=(unpack(endChar+'l',rawRecLen))[0]

        # Read version; read fortran footer+header.
        header["version"] = unpack(endChar+'d',f.read(recLen))[0]

        (oldLen, recLen)=unpack(endChar+'2l',f.read(8))

        # Read grid size information.
        (header["nlons"],header["nlats"],header["nalts"]) = \
            unpack(endChar+'lll',f.read(recLen))
        (oldLen, recLen)=unpack(endChar+'2l',f.read(8))

        # Read number of variables.
        header["nvars"]=unpack(endChar+'l',f.read(recLen))[0]
        (oldLen, recLen)=unpack(endChar+'2l',f.read(8))

        # Collect variable names.
        for i in range(header["nvars"]):
            v = unpack(endChar+'%is'%(recLen),f.read(recLen))[0]
            if (file == filelist[0]):
                header["vars"].append(v.decode('utf-8').replace(" ",""))
            (oldLen, recLen)=unpack(endChar+'2l',f.read(8))

        # Extract time. 
        (yy,mm,dd,hh,mn,ss,ms)=unpack(endChar+'lllllll',f.read(recLen))
        header["times"].append(datetime(yy,mm,dd,hh,mn,ss,ms*1000))

        f.close()

    header["shortname"] = variables.get_short_names(header["vars"])
    header["units"] = get_gitm_units(filelist[0], header["vars"])
    header["longname"] = variables.get_long_names(header["vars"],
                                                  header["units"])

    return header


#-----------------------------------------------------------------------------


def read_gitm_one_file(file_to_read, varlist=[-1], verbose=True):
    r""" Read list of variables from one GITM file

    Parameters
    ----------
    file_to_read: GITM file to read
    varlist: list of variable NUMBERS to read. Use [-1] (default) for all variables.
    verbosr: bool - print extra info when running? Default = True

    Returns
    -------
    data["times"]: datetime of the file
    data[NUMBER]: data that is read in.
                  NUMBER goes from 0 - number of vars read in (0-3 typical)
    (Also include header information, as described above)
    """

    # Double check input arguments
    if isinstance(varlist, (str, int, float)):
        raise TypeError("read_gitm_one_file must be called with a list of ints!\n"
                        "Maybe try using the default value of [-1] instead.")

    if '~' in file_to_read:
        file_to_read = os.path.expanduser(file_to_read)

    if verbose:
        print('-> Reading file : ' + file_to_read, ' --> Vars : ', varlist)

    data = {"version": 0, \
            "nlons": 0, \
            "nlats": 0, \
            "nalts": 0, \
            "nblocks": 0, \
            "nvars": 0, \
            "times": 0, \
            "vars": [],
            "shortname": [], \
            "longname": [], \
            "data": {},
            }

    with open(file_to_read, 'rb') as f:
    
        # This is all reading header stuff:
        endChar='>'
        rawRecLen=f.read(4)
        rec_len = (unpack(endChar + 'l', rawRecLen))[0]
        if rec_len > 10000 or rec_len < 0:
            # Ridiculous record length implies wrong endian.
            endChar='<'
            rec_len = (unpack(endChar + 'l', rawRecLen))[0]
    
        # Read version; read fortran footer+data.
        data["version"] = unpack(endChar + 'd', f.read(rec_len))[0]
    
        (oldLen, recLen)=unpack(endChar+'2l',f.read(8))
    
        # Read grid size information.
        (data["nLons"],data["nLats"],data["nAlts"]) = \
            unpack(endChar+'lll',f.read(recLen))
        (oldLen, recLen)=unpack(endChar+'2l',f.read(8))
    
        # Read number of variables.
        data["nVars"]=unpack(endChar+'l',f.read(recLen))[0]
        (oldLen, recLen)=unpack(endChar+'2l',f.read(8))
    
        if (varlist[0] == -1):
            varlist = np.arange(data['nVars'])
    
        # Collect variable names.
        for i in range(data["nVars"]):
            v = unpack(endChar+'%is'%(recLen),f.read(recLen))[0]
            data["vars"].append(v.decode('utf-8').replace(" ",""))
            (oldLen, recLen)=unpack(endChar+'2l',f.read(8))
    
        # Extract time. 
        (yy,mm,dd,hh,mn,ss,ms)=unpack(endChar+'lllllll',f.read(recLen))
        data["times"] = datetime(yy,mm,dd,hh,mn,ss,ms*1000)
    
        # Header is this length:
        # Version + start/stop byte
        # nLons, nLats, nAlts + start/stop byte
        # nVars + start/stop byte
        # Variable Names + start/stop byte
        # time + start/stop byte
    
        iHeaderLength = 84 + data["nVars"] * 48
    
        nTotal = data["nLons"]*data["nLats"]*data["nAlts"]
        iDataLength = nTotal*8 + 4+4

        for iVar in varlist:
            f.seek(iHeaderLength+iVar*iDataLength)
            s=unpack(endChar+'l',f.read(4))[0]
            data["data"][iVar] = np.array(unpack(endChar+'%id'%(nTotal),f.read(s)))
            data["data"][iVar] = data["data"][iVar].reshape( 
                (data["nLons"],data["nLats"],data["nAlts"]),order="F")

    data["shortname"] = variables.get_short_names(data["vars"])
    data["units"] = get_gitm_units(file_to_read, data["vars"])
    data["longname"] = variables.get_long_names(data["vars"], data["units"])

    return data

# -----------------------------------------------------------------------------
# This reads in a series of vars / files and returns the 3D information
#-----------------------------------------------------------------------------

def read_gitm_all_files(filelist, varlist=[-1], verbose=False):

    filelist = util.any_to_filelist(filelist)

    # Get the prefixes for all entries in filelist;
    prefixes = np.unique([file.split('/')[-1].split('_')[0] for file in filelist])
    if len(prefixes) > 1: # make sure there is only one output type.
        raise ValueError("Multiple output types cannot be read by this function."
                        "\n\tProvided: " + str(prefixes))

    # first read in spatial information:
    vars = [0, 1, 2]
    spatial = read_gitm_one_file(filelist[0], vars, verbose=verbose)
    spatialData = spatial["data"]

    # Convert from rad to deg, except 2DMEL's mlon/mlat (already deg)
    lons = spatialData[0]
    if (spatial["vars"][0] != 'mlon'):
        lons = np.degrees(lons)
    nLons = len(lons[:, 0, 0])
    lats = spatialData[1]
    if (spatial["vars"][1] != 'mlat'):
        lats = np.degrees(lats)
    nLats = len(lats[0, :, 0])
    alts = spatialData[2] / 1000.0  # Convert from m to km
    nAlts = len(alts[0, 0, :])

    nTimes = len(filelist)
    if varlist != [-1]:
       nVars = len(varlist)
    else: # varlist=[-1] means we read in all variables
        nVars = read_gitm_headers(filelist[0], verbose=verbose)['nvars']
        varlist = list(range(nVars))

    if (nVars == 1):
        allData = np.zeros((nTimes, nLons, nLats, nAlts))
    else:
        allData = np.zeros((nTimes, nVars, nLons, nLats, nAlts))

    allTimes = []
    for iTime, filename in enumerate(filelist):
        data = read_gitm_one_file(filename, varlist, verbose=verbose)
        allTimes.append(data["times"])
        for iVar, var in enumerate(varlist):
            if (nVars == 1):
                allData[iTime, :, :, :] = data["data"][var][:, :, :]
            else:
                allData[iTime, iVar, :, :, :] = data["data"][var][:, :, :]

    vars = []
    for var in varlist:
        vars.append(data['vars'][var])
    units = get_gitm_units(filelist[0], vars)

    data = {'times': allTimes,
            'data': allData,
            'vars': vars,
            'shortname': variables.get_short_names(vars),
            'longname': variables.get_long_names(vars, units),
            'units': units,
            'lons': lons,
            'lats': lats,
            'alts': alts,
            'ntimes': nTimes,
            'nvars': nVars,
            'nlons' : nLons,
            'nlats': nLats,
            'nblocks': 0,
            'nalts': nAlts}
    if verbose:
        print('data keys : ', data.keys())
    return data

#-----------------------------------------------------------------------------

def read_logfile(logfilename=None, datadir=None, verbose=False):
    """ Read GITM logfile to a dictionary. Either datapath or logfile must be provided.
    
    Parameters
    ----------
    logfile: (str/path) - path to logfile to read. Default None.
    datadir: (str/path) - path to GITM data directory. Default None.
    verbose: (bool) - print extra info when running? Default = False
    
    Returns
    -------
    logdata: (dict) - dictionary containing logfile information

    Notes
    -----
    - If datadir is provided, will look for the most recent logfile in that directory.
    - This should be the directory in which model outputs are stored.
    """

    logdata = logfile.read_logfile(logfilename, datadir, verbose)
    return logdata

# ----------------------------------------------------------------------------
# this will write out a single GITM output file.
#  - file is the output file name
#  - data is a dictionary that contains:
#    - version
#    - nLonsTotal
#    - nLatsTotal
#    - nAltsTotal
#    - nVars
#    - time
#    - vars
#    - all of the variable names (which should be the same as in vars
#      including lon, lat, alt
# ----------------------------------------------------------------------------

def write_gitm_file(file, data, isVerbose = False):

    if (isVerbose):
        print(' -> Writing Fortran Binary file : ', file)
    fp = FortranFile(file, 'w')

    val = np.array([data["version"]], dtype = np.float64)
    fp.write_record(val)
    iVals = [data["nLonsTotal"], data["nLatsTotal"], data["nAltsTotal"]]
    fp.write_record(np.array(iVals, dtype = np.int32))

    # Write out variables!
    val = np.array([data["nVars"]], dtype = np.int32)
    fp.write_record(val)
    for var in data["vars"]:
        varpad = var.ljust(40).encode('utf-8')
        fp.write_record(varpad)

    # Write out time:
    ymdhmsm = np.array([data["time"].year, \
                        data["time"].month, \
                        data["time"].day, \
                        data["time"].hour, \
                        data["time"].minute, \
                        data["time"].second, \
                        int(data["time"].microsecond/1000.0)], \
                      dtype=np.int32)
    fp.write_record(ymdhmsm)
            
    for iVar in np.arange(data["nVars"]):
        v = data["vars"][iVar]
        vals = np.array(data[v], dtype = np.float64)
        fp.write_record(vals)
    
    fp.close()
    
