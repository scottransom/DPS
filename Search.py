#!/usr/bin/python

###############################################################################
# Class: SearchDPS                                                             #
# Searches a dynamic power spectrum, preferably an instance of the class       #
# MakeDPS.  The search is a modified idea from Adam Chandler's thesis project. #
# A search hourglass size is specified from which a window size is calculated. #
# A certain percentage of the points in the window are deisgnated as 'top      #
# powers', which are distributed evenly across the intervals.  The width of the#
# window is such that a cone with the specified opening size which starts from#
# one of these 'top powers' at the top or botom of the DPS will extend across #
# the DPS and the base of the cone at the opposite size designates the window  #
# size.  The algorithm starts at each of these top powers in the first, middle,#
# and last rows and looks for high powers in adjacent intervals within the    #
# search cone.  Note that when starting at one of the top powers at the middle #
# of the DPS, the cone opening is doubled so that the search hourglass remains #
# contained within the window.  From the initial 'top power', the search looks #
# for the nearest 'top power' in the adjancent row and moves to it, otherwise  #
# it moves to the highest power in that row.  The search cone(s) are never     #
# redrawn.  This method is employed so that if searching over random noise,   #
# then the search will encounter half the total number of 'top powers' in a    #
# given window since half the are is searched for 'top 'powers'.  The distance #
# walked is kept track of and tied to the initial starting column.  The search #
# then steps through the DPS frequencies, overlapping windows as specified.  A #
# histogram of the distances is plotted.  The random walks will form a         #
# Gaussian, whereas signals from binary pulsars should pile up somewhere       #
# between 0 and the Gaussian.  Interference and solitary pulsars should have   #
# distance ~0.  The result dictionaries are packaged into a pickle for later   #
# examination.  This search isn't particularly sensitive to a spoiled interval #
# and should find pulsars hidden beneath.  The algorithm can search over a     #
# number of specified hourglass sizes, and the code is easily tailored to      #
# modify the overall search algorithm.  There are display options for viewing  #
# the DPS, the 'top powers', and the paths walked across the DPS.              #
#                                                                             #
# Written by Tim Pennucci, Summer 2008                                         #
###############################################################################

import numpy as np
import pickle, sys, time


class SearchDPS:
    def __init__(self, DPS):

        self.picklefile = DPS
        self.basefilename = self.picklefile[: self.picklefile.find(".pick")]
        print("\nInitializing dynamic spectrum on %s" % (self.picklefile))
        info = pickle.load(open(self.picklefile))

        self.numintervals = info[3]
        self.numsamples = info[4]
        self.intervallength = info[5]
        self.dr = info[6]
        # need to close self.picklefile?

        # startfreq = 889 #Hz
        # endfreq = 891 #Hz
        # self.dpsstart = startfreq*self.intervallength/self.dr
        # self.dpsend = endfreq*self.intervallength/self.dr
        self.dpsstart = 0
        self.dpsend = None
        self.dps = info[0][:, self.dpsstart : self.dpsend]
        self.rbins = info[1][self.dpsstart : self.dpsend]
        self.freqs = info[2][self.dpsstart : self.dpsend]
        self.rlen = len(self.rbins)

        self.rrange = 10  # Set search hourglass sizes; half the strip length searched in the adjacent interval.
        self.fraction = 200  # Fraction of total points in a window at which to start searches, distributed evenly across all intervals
        self.overlap = 0.9  # Move window over by what percent...
        self.results = []

        if showdps:
            plot2d(
                self.dps,
                title="Dyanmic Spectrum: " + self.basefilename,
                rangex=(self.freqs[0], self.freqs[-1]),
                rangex2=(0, len(self.rbins)),
                labx="Spin Frequency (Hz)",
                laby="Interval",
                image="antigrey",
                aspect=0.66,
            )

        # HERE WE GO...
        self.windowsize = (self.numintervals - 1) * self.rrange * 2
        tottoppwrs = self.numintervals * self.windowsize / self.fraction
        numtoppwrs = tottoppwrs / self.numintervals  # Number of top powers per row
        if numtoppwrs == 0:
            numtoppwrs = 1
        # print self.windowsize, tottoppwrs, numtoppwrs, self.numintervals #debug
        self.startbin = 10000  # Start at 0 or some much higher frequency (100 Hz?)
        self.endbin = self.startbin + self.windowsize
        while self.endbin < len(self.rbins):
            percent = (self.endbin * 100) / float(self.rlen)
            # print '%.2f%% done'%percent
            searchwindow = self.dps[
                :, self.startbin : self.endbin
            ]  # Window for finding top powers
            self.toppwrlocs = (
                np.argsort(searchwindow)[:, -numtoppwrs:] + self.startbin
            )  # column indices of toppwrs in absolute coordinates (not reative to the search window)
            # print self.endbin #debug
            for ii in [
                0,
                self.numintervals / 2,
                self.numintervals - 1,
            ]:  # ...in first, middle, last row,...
                for jj in range(numtoppwrs):  # ...start at each top power...
                    rRange = self.rrange
                    loc = np.array(
                        [ii, self.toppwrlocs[ii, jj]]
                    )  # Current toppwr location
                    # print loc #debug
                    if showpts or showpaths:
                        ppgplot.pgsci(ii + 2)
                    if showpts:
                        ppgplot.pgpt(
                            np.array([self.freqs[loc[1]]]), np.array([loc[0]]), 3
                        )
                    fdistances = np.array([])  # List of distances in the foward cone
                    bdistances = np.array([])  # List of distances in the backward cone
                    xpts = [
                        self.freqs[loc[1]]
                    ]  # Column coordindates of points moved to
                    ypts = [loc[0]]  # Row coordinates...
                    if ii == self.numintervals / 2:
                        rRange *= 2
                    # print rRange #debug
                    searchloc = self.search(
                        loc, rRange, 1
                    )  # Initialize search generator for foward search
                    xx = ii
                    while (
                        xx < self.numintervals - 1
                    ):  # ...search the foward part of hourglass...
                        (newloc, fdistances, counter) = next(searchloc)
                        xx = newloc[0]
                        # print newloc #debug
                        try:
                            xpts.append(self.freqs[newloc[1]])
                        except IndexError:
                            pass
                        ypts.append(newloc[0])
                    searchloc.close()
                    if showpaths:
                        ppgplot.pgline(np.array(xpts), np.array(ypts))
                    xpts = [self.freqs[loc[1]]]
                    ypts = [loc[0]]
                    searchloc = self.search(
                        loc, rRange, -1
                    )  # Initialize search generator for backward search
                    xx = ii
                    while xx > 0:  # ...then search the backward part....
                        (newloc, bdistances, counter) = next(searchloc)
                        xx = newloc[0]
                        # print newloc #debug
                        try:
                            xpts.append(self.freqs[newloc[1]])
                        except IndexError:
                            pass
                        ypts.append(newloc[0])
                    searchloc.close()
                    # print counter #debug?
                    if showpaths:
                        ppgplot.pgline(np.array(xpts), np.array(ypts))
                    # print len(fdistances), len(bdistances) #debug
                    # print fdistances #debug
                    # print bdistances #debug
                    fsigns = self.signswitch(fdistances)
                    bsigns = self.signswitch(bdistances)
                    signs = fsigns + bsigns
                    # print signs #debug
                    fdistances = np.abs(fdistances)
                    bdistances = np.abs(bdistances)
                    distance = sum(fdistances) + sum(
                        bdistances
                    )  # Total distance walked
                    # distance = (sum(fdistances**2) + sum(bdistances**2))**0.5 #sum the squares?
                    # print distance #debug
                    self.results.append((loc[1], distance, signs))
            self.startbin += (
                self.windowsize * self.overlap
            )  # Move over to next search window and start again,
            self.endbin += self.windowsize * self.overlap  # overlapping by ten percent

    def search(self, loc, rrange, sign):  # Search generator!
        coord = tuple(
            loc
        )  #'coordinate' of the top power being searched in the DPS, (row, column) --> '(y,x)'
        newcoord = tuple(loc)  #'coordinate' of high power if not top power
        deltax = rrange
        deltay = sign
        distances = []
        counter = 0
        next = np.array([])
        while 1:
            # print coord, newcoord #debug
            stripstart = coord[1] - deltax
            if stripstart < 0:
                stripstart = 0
            stripend = coord[1] + deltax + 1
            if stripend > len(self.rbins):
                stripend = len(self.rbins) - 1
            strip = self.dps[
                coord[0] + deltay, stripstart:stripend
            ]  # Next strip in the hourglass
            # print len(strip) #debug
            next = np.array(
                [
                    x
                    for x in self.toppwrlocs[coord[0] + deltay, :]
                    if x in np.argsort(strip) + (coord[1] - len(strip) / 2)
                ]
            )  # Column indices of top powers in the next row, if there is one.
            if (
                len(next) == 0
            ):  # If there is no top power in strip, go to highest power but do not redraw hourglass
                distances.append(
                    newcoord[1] - (np.argmax(strip) + (coord[1] - len(strip) / 2))
                )
                newloc = np.array(
                    [newcoord[0] + sign, np.argmax(strip) + (coord[1] - len(strip) / 2)]
                )
                yield (newloc, np.array(distances), counter)
                newcoord = tuple(
                    newloc
                )  # New location coordinates, but hourglass is still drawn around coord
                deltax += rrange  # Next strip will be 2 x rrange longer
                deltay += sign  # Building the hourglass
            else:  # Else, go to the closest top power
                signs = np.sign(newcoord[1] - next)
                distsign = signs[np.argmin(abs(newcoord[1] - next))]
                distances.append(np.min(abs(newcoord[1] - next)) * distsign)
                newloc = np.array(
                    [newcoord[0] + sign, next[np.argmin(abs(newcoord[1] - next))]]
                )
                counter += 1
                yield (newloc, np.array(distances), counter)
                # coord = tuple(newloc) #New location will be center of new hourglass
                newcoord = tuple(newloc)
                deltax += rrange  # Next strip will be 2 x rrange longer
                deltay += sign
            # print coord, newcoord #debug

    def signswitch(self, distances):
        count = 0
        for ii in range(len(distances) - 1):
            if np.sign(distances[ii]) != np.sign(distances[ii + 1]):
                if np.sign(distances[ii]) != 0 and np.sign(distances[ii + 1]) != 0:
                    if abs(distances[ii]) > 25 and abs(distances[ii + 1]) > 25:
                        count += 1
                    else:
                        pass
            else:
                pass
        return count


###!!!HIST AND UNPACKING OF RESULTS WILL BE ALL EFFED UP!!!###
if __name__ == "__main__":
    import matplotlib.pyplot as plt
    from Pgplot import *

    showdps = 0  # Show DPS
    showpts = 0  # Show toppwrs
    showpaths = 0  # Show paths walked
    makeresults = 1  # Make results pickle
    starttime = time.time()
    dps = SearchDPS(sys.argv[1])
    duration = (time.time() - starttime) / 3600
    if makeresults:
        results = open(dps.basefilename + "_resultsTEST.pick", "w")
        pickle.dump([dps.results, dps.dpsstart, dps.dpsend], results, protocol=2)
        results.close()
    print("Search took", duration, "hours.")
    if showdps:
        closeplot()

# SEEMS TO WORK BEST WITH SMALLER WINDOW SIZES, AND LARGER/SAME HOURGLASS SIZE, RELATIVELY
# need to figure out mean distance for given hourglass size through noise and set detection threshold
# abnormally high distances for some...?
# maybe have it still not redraw cone after finding a top power?
# if it redraws with every top power, then from that new power to the top/bottom should have the same path as when it starts at that power and moves in the same direction
# maybe have it compute the top powers in each row, but only start searching at top or bottom?
# higher harmonics will have greater distances
# kill rows? detrend?
# ones = np.zeros((numintervals, len(dps[slice][1])))
# for ii in range(numintervals):
#    ones[ii][toppwrlocs[ii] = 1
# ones.sum(0)
