#!/usr/bin/env python3
""" This is a simple lat/lon plotter
"""

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import argparse

from pyitm.fileio import gitmio, util
from pyitm.modeldata import utils
from pyitm.plotting import plotutils

def get_args():

    parser = argparse.ArgumentParser(
        description = 'Plot Aether / GITM model results')
    
    # select altitude to plot:
    parser.add_argument('-lon', metavar = 'lon', default = 180.0, type = float, \
                        help = 'longitude in deg (closest, -1 for zonal average)') 

    # select altitude to plot:
    parser.add_argument('-ilon', metavar = 'ilon', default = -1, type = int, \
                        help = 'longitude index (> -1 to use this instead of lon)') 

    # variable to plot as a number
    parser.add_argument('-var',  \
                        default = '3', \
                        help = 'variable to plot (number)')

    # User can set max and min of the colorbar:
    parser.add_argument('-mini',  default = 1e32, type = float, \
                        help = 'manually set the minimum value for the plots')
    parser.add_argument('-maxi',  default = -1e32, type = float, \
                        help = 'manually set the maxiumum value for the plots')
    
    parser.add_argument('-latmin',  default = -90, type = float, \
                        help = 'manually set the minimum latitude for the plots')
    parser.add_argument('-latmax',  default = 90, type = float, \
                        help = 'manually set the maxiumum latitude for the plots')
    parser.add_argument('-altmin',  default = 0, type = float, \
                        help = 'manually set the minimum altitude for the plots')
    parser.add_argument('-altmax',  default = 360, type = float, \
                        help = 'manually set the maxiumum altitude for the plots')

    parser.add_argument('-log',  \
                        action='store_true', default = False, \
                        help = 'plot the log10() of the data')
    
    parser.add_argument('-list',  \
                        action='store_true', default = False, \
                        help = 'list variables in file')

    # directory to use as a background, so you can subtract one run from another
    parser.add_argument('-backdir',  \
                        default = '', \
                        help = 'background directory to subtract off')
    parser.add_argument('-percent',  \
                        action='store_true', default = False, \
                        help = 'plot percent different (if backdir specified)')

    # Get the files to plot:
    parser.add_argument('filelist', nargs='+', \
                        help = 'list files to use for generating plots')

    parser.add_argument('-start',  default = None, \
                        help = 'first time to plot (index or date string)')
    parser.add_argument('-stop',  default = None, \
                        help = 'last time to plot (index or date string)')
    parser.add_argument('-time',  default = None, \
                        help = 'only plot the time nearest this (index or date string)')
    parser.add_argument('-step',  default = None, type = int, \
                        help = 'only plot every step-th time between start and stop')

    args = parser.parse_args()

    return args

# -----------------------------------------------------------------------------
# Plot, assuming no blocks, just a nice sphere
# -----------------------------------------------------------------------------

def plot_lon_cut_noblocks(args, allData):

    nLons, nLats, nAlts = np.shape(allData['lons'])

    if (args.ilon > -1):
        iLon = args.ilon
        realLon = 0.0
    else:
        if (args.lon >= 0):
            lonGoal = args.lon
            lons1d = allData['lons'][:, int(nLats/2), 0]
            diff = np.abs(lons1d - lonGoal)
            iLon = np.argmin(diff)
            realLon = lons1d[iLon]
        else:
            realLon = -1.0
            iLon = -1

    alts1d = allData['alts'][iLon, 0, :]
    lats1d = allData['lats'][iLon, :, 0]
    # make this more generic:
    alts2dr = np.zeros((nLats, nAlts+1))
    alts2d = np.zeros((nLats+1, nAlts+1))
    lats2dr = np.zeros((nLats+1, nAlts))
    lats2d = np.zeros((nLats+1, nAlts+1))
    for iAlt in range(nAlts):
        lats2dr[:,iAlt] = utils.move_centers_to_edges(allData['lats'][iLon, :, iAlt])
    for iLat in range(nLats+1):
        lats2d[iLat,:] = utils.move_centers_to_edges(lats2dr[iLat,:])
    for iLat in range(nLats):
        alts2dr[iLat, :] = utils.move_centers_to_edges(allData['alts'][iLon, iLat, :])
    for iAlt in range(nAlts+1):
        alts2d[:, iAlt] = utils.move_centers_to_edges(alts2dr[:, iAlt])

    #altsEdge = utils.move_centers_to_edges(alts1d)
    #latsEdge = utils.move_centers_to_edges(lats1d)

    allSlices = utils.data_slice(allData, iLon = iLon)
    varName = allData['longname'][0]
    sVarNum = allData['shortname'][0] + '_'
    
    if (args.lon < 0):
        sLonNum = 'lonZave_'
    else:
        sLonNum = 'lon%04d_' % int(realLon)

    if (len(args.backdir) > 0):
        sLonNum = sLonNum + 'diff_'
        if (args.percent):
            varName = varName + ' (Per. Diff.)'
        else:
            varName = varName + ' (Diff.)'

    if (args.log):
        allSlices = np.log10(allSlices)
        varName = 'log10(' + varName + ')'
        sLonNum = sLonNum + 'log_'

    allTimes = allData['times']

    # get min and max values, plus color table:
    dataMinMax = plotutils.get_min_max_data(allSlices, alts1d, \
                     yMin = args.altmin, yMax = args.altmax, \
                     color = 'red', \
                     minVal = args.mini, maxVal = args.maxi,
                     isLog = args.log)

    dpi = 120

    for iTime, uTime in enumerate(allTimes):

        fig = plt.figure(figsize=(10, 5.5), dpi = dpi)
        ax = fig.add_axes([0.07, 0.06, 0.97, 0.9])

        title = uTime.strftime("%d %b %Y %H:%M:%S UT")
        if (iLon > -1):
            title = title + '; Lon: %.0f deg' % realLon
        else:
            title = title + '; Zonal Average'
        value2d = allSlices[iTime, :, :] #.transpose()
        con = ax.pcolormesh(lats2d, alts2d, value2d, \
                            cmap = dataMinMax['cmap'], \
                            vmin = dataMinMax['mini'], \
                            vmax = dataMinMax['maxi'])
        ax.set_ylim(args.altmin, args.altmax)
        ax.set_xlim(args.latmin, args.latmax)
        #ax.set_aspect(1.0)
        ax.set_title(title)

        cbar = fig.colorbar(con, ax = ax, shrink = 0.75, pad = 0.02)
        cbar.set_label(varName, rotation=90)

        sTimeOut = uTime.strftime('%y%m%d_%H%M%S')
        outFile = sVarNum + sLonNum + sTimeOut + '.png'
        print(" ==> Writing file : ", outFile)
        fig.savefig(outFile, dpi = dpi)
        plt.close(fig)
        
    return

# -----------------------------------------------------------------------------
# plot with a bunch of different blocks
# -----------------------------------------------------------------------------

def plot_lon_cut_wblocks(args, allData):

    realLon = args.lon
    nBlocks = allData['nblocks']
    
    if (args.ilon > -1):
        iLon = args.ilon
        realLon = iLon
    else:
        if (args.lon >= 0):
            lonGoal = args.lon
            # this is wrong.
            lons1d = allData['lons'][0, :, 0, 0]
            diff = np.abs(lons1d - lonGoal)
            iLon = np.argmin(diff)
            realLon = lons1d[iLon]
        else:
            realLon = -1.0
            iLon = -1

    allSlices = utils.data_slice(allData, iLon = iLon)

    varName = allData['longname'][0]
    sVarNum = allData['shortname'][0] + '_'
        
    if (args.lon < 0):
        sLonNum = 'lonZave_'
    else:
        sLonNum = 'lon%04d_' % int(realLon)

    if (args.log):
        allSlices = np.log10(allSlices)
        varName = 'log10(' + varName + ')'
        sLonNum = sLonNum + 'log_'

    if (len(args.backdir) > 0):
        sLonNum = sLonNum + 'diff_'

    allTimes = allData['times']

    # get min and max values, plus color table:
    print(np.shape(allSlices))
    withoutGhostCells = allSlices[:,:,2:-2,2:-2]
    dataMinMax = plotutils.get_min_max_data(withoutGhostCells, None, \
                    color = 'red', \
                    minVal = args.mini, maxVal = args.maxi)

    dpi = 120

    for iTime, uTime in enumerate(allTimes):

        fig = plt.figure(figsize=(10, 5.5), dpi = dpi)
        ax = fig.add_axes([0.08, 0.07, 0.99, 0.89])

        title = uTime.strftime("%d %b %Y %H:%M:%S UT")
        if (iLon > -1):
            title = title + '; Lon: %.0f deg' % realLon
        else:
            title = title + '; Zonal Average'

        for iBlock in range(nBlocks):
            alts2d = allData['alts'][iBlock, iLon, 2:-2, 2:-2]
            lats2d = allData['lats'][iBlock, iLon, 2:-2, 2:-2]
            #altsEdge = utils.move_centers_to_edges(alts1d)
            #latsEdge = utils.move_centers_to_edges(lats1d)
            value2d = allSlices[iTime, iBlock, 2:-2, 2:-2]
            con = ax.scatter(lats2d, alts2d, c = value2d, \
                             cmap = dataMinMax['cmap'], \
                             vmin = dataMinMax['mini'], \
                             vmax = dataMinMax['maxi'], s=1)
            nLats = len(lats2d[:,0])
            nAlts = len(lats2d[0,:])
            # Draw edges:
            ax.plot(lats2d[0,:], alts2d[0, :], color='b', linewidth=0.75)
            ax.plot(lats2d[nLats-1,:], alts2d[nLats-1, :], color='b', linewidth=0.75)
            ax.plot(lats2d[:,0], alts2d[:, 0], color='b', linewidth=0.75)
            ax.plot(lats2d[:,nAlts-1], alts2d[:, nAlts-1], color='b', linewidth=0.75)
            mL = np.mean(lats2d)
            mA = np.mean(alts2d)
            ax.text(mL, 500, 'Block %d' % (iBlock+1), horizontalalignment='center')

            if (np.mean(lats2d) > 0):
                for iLat in range(0, nLats, 2):
                    ax.plot(lats2d[iLat,:], alts2d[iLat, :], color='k', linewidth=0.25)
                iLat = nLats-1
                ax.plot(lats2d[iLat,:], alts2d[iLat, :], color='k', linewidth=0.25)
            else:
                for iLat in range(nLats-1, 0, -2):
                    ax.plot(lats2d[iLat,:], alts2d[iLat, :], color='k', linewidth=0.25)
                iLat = 0
                ax.plot(lats2d[iLat,:], alts2d[iLat, :], color='k', linewidth=0.25)
            for iAlt in range(0, nAlts, 8):
                ax.plot(lats2d[:,iAlt], alts2d[:,iAlt], color='k', linewidth=0.25)
        ax.set_ylim(args.altmin, args.altmax)
        ax.set_xlim(args.latmin, args.latmax)
        #ax.set_aspect(1.0)
        ax.set_title(title)
        ax.axhline(100.0, linewidth=2.0, color = 'k')
        ax.text(0.0, -500, 'Non-physical Cells', horizontalalignment='center')

        cbar = fig.colorbar(con, ax = ax, shrink = 0.75, pad = 0.02)
        cbar.set_label(varName, rotation=90)
        ax.set_ylabel('Altitude (km)')
        ax.set_xlabel('Latitude (deg)')

        sTimeOut = uTime.strftime('%y%m%d_%H%M%S')
        outFile = sVarNum + sLonNum + sTimeOut + '.png'
        print(" ==> Writing file : ", outFile)
        fig.savefig(outFile, dpi = dpi)
        plt.close(fig)
    
    return


# -----------------------------------------------------------------------------
# Needed to run main script as the default executable from the command line
# -----------------------------------------------------------------------------

if __name__ == '__main__':

    # Get the input arguments
    args = get_args()
    filelist = args.filelist
    varToPlot = args.var

    if (args.list):
        util.list_file_info(filelist)
        exit()

    allData = util.read_all_files(filelist, varToPlot, verbose = True,
                                  start = args.start, stop = args.stop,
                                  time = args.time, step = args.step)

    if (len(args.backdir) > 0):
        backfiles = util.find_files_in_different_directory(filelist, dir = args.backdir)
        allBackground = util.read_all_files(backfiles, varToPlot, verbose = True,
                                            start = args.start, stop = args.stop,
                                            time = args.time, step = args.step)
        allData = utils.subtract_all_slices(allData, allBackground, percent = args.percent)

    if (allData['nblocks'] == 0):
        plot_lon_cut_noblocks(args, allData)
    else:
        plot_lon_cut_wblocks(args, allData)

