#!/usr/bin/python
######################################################################
#  Class ::  searchDPS
#
#   Description: searchDPS is a data structure that containing a
#     makeDPS object.  This class structure moves the makeDPS object
#     searching for binary pulsar signals using various techiques.
#     Potential candidates selected are plotted during run time either
#     on screen or printed to a postscript file for review later.
#
#  Created on:  2005/07/06
#  Modified on: 2005/08/03
#  Last Modified by:  Mike McCarty
#  Cleaned up (somewhat) by Scott Ransom, May 2007
#  More cleaning/modifying: Tim Pennucci, Summer 2008
######################################################################
from makeDPS import *
from Pgplot import *
from hough_transform import *
import psr_utils as psr
import numpy as np
import scipy as sp


class searchDPS:
    def __init__(
        self,
        srcdatfile,
        intervals,
        harms,
        maxz,
        noffdot=0,
        interbin=0,
        forcelessN=0,
        picklefile=None,
    ):
        self.DPS = makeDPS(
            srcdatfile,
            intervals,
            harms,
            maxz,
            noffdot,
            interbin,
            forcelessN,
            picklefile,
        )
        self.dschunk = self.DPS.getSubset()
        self.dsSaves = {}
        self.pts = []
        self.ht = 0
        self.peaks = 0

        # Dictionary for labeling known pulsars
        # values shouls be name: freq
        # example:  self.psrs_dict = {'Ter5A':  86.481636, 'Ter5C': 118.538253}
        self.psrs_dict = {}

    def goto(self, freq):
        self.DPS.gotoSubset(freq)
        self.dschunk = self.DPS.getSubset()

    def __next__(self):
        self.DPS.nextSubset()
        self.dschunk = self.DPS.getSubset()

    def prev(self):
        self.DPS.prevSubset()
        self.dschunk = self.DPS.getSubset()

    def cleardschunk(self):
        del self.dschunk
        self.dschunk = self.DPS.getSubset()

    def savedschunk(self):
        self.dsSaves.update({str(self.DPS.freq): self.dschunk})

    def hist_noplot(self, bins, range=None):
        """
        hist(data, bins, range=None):
        Return a histogram in one variable.
        data  -- a sequence of data points
        bins  -- the number of bins into which the data is to be sorted
        range -- a tuple of two values, specifying the lower and
                 the upper end of the interval spanned by the bins.
                 Any data point outside this interval will be ignored.
                 If no range is given, the smallest and largest
                 data values are used to define the interval.
        """
        (ys, lox, dx, out) = np.histogram(dschunk, bins, range)
        xs = np.arange(bins, dtype=np.float) * dx + lox + 0.5 * dx
        h = np.asarray([xs, ys])
        maxy = int(1.1 * max(h[1]))
        if maxy == int(1.1 * max(h[1])):
            maxy += 1
        return h

    def kill_lines(self):
        """
        kill_lines(data):
           Returns a 2D matrix where columns and rows filled with large values
              have been replace with the average value in data.
        """
        row_indices = []
        col_indices = []
        for i in range(len(self.dschunk)):
            D, P = psr.KS_test(self.dschunk[i], self.cum_chd)
            if P < 1e-200:
                row_indices.append(i)
        for j in range(len(self.dschunk[0])):
            D, P = psr.KS_test(self.dschunk[:, j], self.cum_chd)
            if P < 1e-200:
                col_indices.append(j)
        for i in range(len(row_indices)):
            self.dschunk[row_indices[i], :] = 0.0
        for i in range(len(col_indices)):
            self.dschunk[:, col_indices[i]] = 0.0

    def kill_noisey_row(self):
        LHdschunk = self.DPS.getLastHalfSubset()

        row_means = LHdschunk.mean(1)
        condition = np.fabs(row_means - np.median(row_means)) > 1 * LHdschunk.std(1)
        LHrow_indices = np.arange(len(LHdschunk))[condition]

        row_means = self.dschunk.mean(1)
        condition = np.fabs(row_means - np.median(row_means)) > 1 * self.dschunk.std(1)
        row_indices = np.arange(len(self.dschunk))[condition]

        for ii in range(len(row_indices)):
            self.dschunk[row_indices[ii], :] = 0.0

        for ii in range(len(LHrow_indices)):
            self.dschunk[LHrow_indices[ii], :] = 0.0

    def cum_exp_dist(self, x):
        return 1.0 - np.exp(-x)

    def cum_chd(self, x):
        return sp.special.chdtr(8, 2 * x)

    def computedistance(self, numoftopvalues=5, plot_track=1):
        # numoftopvalues -- number of top power values to calculate
        # plot_track -- plots the path of the algorithm through
        #               the dschunk (1 = plot, 0 = no plot)
        totaldistances = np.zeros(numoftopvalues)

        # Computes the top power levels for the entire matrix, dschunk.
        topvalues = np.argsort(self.dschunk)[:, -numoftopvalues:]
        dsclength = len(self.dschunk[0])
        # Calculates total distances for each of the numoftopvalues in the first row of dschunk
        for ii in range(numoftopvalues):
            #            last_plot_tracker = ((self.DPS.rlowfreq)/(4*self.DPS.intervallength),0)

            #  Initalize oldloc to be the ii^th top power value in the first row
            oldloc = topvalues[0][ii]
            if plot_track:
                #  Gives PGPlot the ii^th top power value in the first row
                ppgplot.pgsci(ii + 2)
                ppgplot.pgpt(
                    np.asarray(
                        [(self.DPS.rlowfreq + oldloc) / (4 * self.DPS.intervallength)]
                    ),
                    np.asarray([0]),
                    3,
                )
            last_plot_tracker = (
                (self.DPS.rlowfreq + oldloc) / (4 * self.DPS.intervallength),
                0,
            )
            for jj in range(1, len(self.dschunk)):
                #  Search for the location of the power with the shortess distance to oldloc throughout entire row
                loc = topvalues[jj, np.argmin(abs(topvalues[jj] - oldloc))]

                #  Compute distance values
                rowdistance = oldloc - loc

                if plot_track:
                    #  Gives PGPlot the top power value in the current row in the ii^th path
                    ppgplot.pgpt(
                        np.asarray(
                            [(self.DPS.rlowfreq + loc) / (4 * self.DPS.intervallength)]
                        ),
                        np.asarray([jj]),
                        3,
                    )
                    # ppgplot.pgline(asarray([x1,x2]), asarray([y1,y2]))
                    ppgplot.pgline(
                        np.asarray(
                            [
                                last_plot_tracker[0],
                                (self.DPS.rlowfreq + loc)
                                / (4 * self.DPS.intervallength),
                            ]
                        ),
                        np.asarray([last_plot_tracker[1], jj]),
                    )
                    last_plot_tracker = (
                        (self.DPS.rlowfreq + loc) / (4 * self.DPS.intervallength),
                        jj,
                    )
                #  Sum the square of the ii^th distances
                totaldistances[ii] += abs(rowdistance)
                oldloc = loc

        return totaldistances

    ####################################################################
    # Last Modified:  2005/07/10
    # Modified By: Mike
    #
    # Comments:  The running mean distance was include in this function
    #            to allow, at least, an appearance of clearity.
    #
    # ECSU = Error Correction Straight Up
    #
    def computedistanceECSU(self, numoftopvalues=5, plot_track=0):
        totaldistances = np.zeros(numoftopvalues)

        # Computes the top power levels for the entire matrix, dschunk.
        topvalues = np.argsort(self.dschunk)[:, -numoftopvalues:]
        dsclength = len(self.dschunk[0])
        range_half_width = numoftopvalues
        weight = 0.1
        # Calculates total distances for each of the numoftopvalues
        # in the first row of dschunk
        for ii in range(numoftopvalues):
            #  Initalize oldloc to be the ii^th top power value in the first row
            oldloc = topvalues[0][ii]
            if plot_track:
                # Gives PGPlot the ii^th top power value in the first row
                ppgplot.pgsci(ii + 2)
                ppgplot.pgpt(
                    np.asarray(
                        [(self.DPS.rlowfreq + oldloc) / (4 * self.DPS.intervallength)]
                    ),
                    np.asarray([0]),
                    3,
                )
            running_mean_distance = 0
            recovery_count = 0
            last_plot_tracker = (
                (self.DPS.rlowfreq + oldloc) / (4 * self.DPS.intervallength),
                0,
            )
            for jj in range(1, len(self.dschunk)):
                # Search for the location of the power with the shortess
                # distance to oldloc throughout entire row
                loc = topvalues[jj, np.argmin(abs(topvalues[jj] - oldloc))]

                #  Compute distance values
                rowdistance = oldloc - loc
                fabs_rowdistance = np.fabs(rowdistance)
                # After some distances are computed check to see if the new
                # distance is significantly larger then the running_mean_distance
                # and if so use the same location as before.
                if jj > 4:
                    if fabs_rowdistance > 2.5 * running_mean_distance:
                        recovery_count += 1
                        loc = oldloc

                #  Compute new distance values
                rowdistance = oldloc - loc
                fabs_rowdistance = np.fabs(rowdistance)
                if plot_track:
                    #  Gives PGPlot the top power value in the current row in the ii^th path
                    ppgplot.pgpt(
                        np.asarray(
                            [(self.DPS.rlowfreq + loc) / (4 * self.DPS.intervallength)]
                        ),
                        np.asarray([jj]),
                        3,
                    )
                    ppgplot.pgline(
                        np.asarray(
                            [
                                last_plot_tracker[0],
                                (self.DPS.rlowfreq + loc)
                                / (4 * self.DPS.intervallength),
                            ]
                        ),
                        np.asarray([last_plot_tracker[1], jj]),
                    )
                    last_plot_tracker = (
                        (self.DPS.rlowfreq + loc) / (4 * self.DPS.intervallength),
                        jj,
                    )

                #  Compute the running mean distance
                if rowdistance != 0:
                    running_mean_distance = (
                        weight * fabs_rowdistance + (1 - weight) * running_mean_distance
                    )
                #  Sum the square of the ii^th distances
                totaldistances[ii] += rowdistance**2.0
                oldloc = loc
            # print recovery_count
        return totaldistances

    ##################################################################
    # Last Modified:  2005/07/08
    # Modified By: Mike
    #
    # Comments:  Works pretty good most of the time when signal is present,
    #            however when looking a noise it still uses the smaller
    #            range.  Which makes the total distance for noise below the
    #            theshold.  A better way is need to determine when to use
    #            the smaller range.
    # ECRR = Error Correction with Range Reduction
    #
    def computedistanceECRR(self, numoftopvalues=5, plot_track=0):
        totaldistances = np.zeros(numoftopvalues)

        # Computes the top power levels for the entire matrix, dschunk.
        topvalues = np.argsort(self.dschunk)[:, -numoftopvalues:]
        dsclength = len(self.dschunk[0])
        new_range_scale = 6
        range_half_width = new_range_scale * numoftopvalues
        weight = 0.2
        # Calculates total distances for each of the numoftopvalues
        # in the first row of dschunk
        for ii in range(1):
            #            last_plot_tracker = ((self.DPS.rlowfreq)/
            #                                 (4*self.DPS.intervallength),0)
            #  Initalize oldloc to be the ii^th top power value in the first row
            oldloc = topvalues[0][ii]
            if plot_track:
                #  Gives PGPlot the ii^th top power value in the first row
                ppgplot.pgsci(ii + 2)
                ppgplot.pgpt(
                    np.asarray(
                        [(self.DPS.rlowfreq + oldloc) / (4 * self.DPS.intervallength)]
                    ),
                    np.asarray([0]),
                    3,
                )
            running_mean_distance = 0
            correct_recovery_count = 0
            recovery_count = 0
            running_distances = []
            last_plot_tracker = (
                (self.DPS.rlowfreq + oldloc) / (4 * self.DPS.intervallength),
                0,
            )
            for jj in range(1, len(self.dschunk)):
                # Search for the location of the power with the shortess
                # distance to oldlot throughout entire row.
                loc = topvalues[jj, np.argmin(abs(topvalues[jj] - oldloc))]

                #  Compute distance values
                rowdistance = oldloc - loc
                fabs_rowdistance = np.fabs(rowdistance)
                running_distances.append(fabs_rowdistance)
                loc_unmodified = loc
                # After some distances are computed check to see if the
                # new distance is significantly smaller then the
                # running_mean_distance and if so recompute the top power
                # values for a smaller range around the previous row's
                # power location.
                if jj > 4:
                    if fabs_rowdistance > 2.0 * running_mean_distance:
                        recovery_count += 1
                        #  Set the starting and ending locations for the new
                        #  range to look for top power values in.
                        new_range_start = oldloc - range_half_width
                        new_range_end = oldloc + range_half_width

                        #  Making sure the new range is not out of bounds in dschunk
                        if new_range_start < 0:
                            new_range_start = 0
                        if new_range_end > dsclength:
                            new_range_end = dsclength
                        #  Compute the top power levels for the small range
                        # in the current row of dschunk
                        new_range_toploc = np.argsort(
                            self.dschunk[jj][new_range_start:new_range_end]
                        )[-numoftopvalues:]
                        # more_toploc = argsort(self.dschunk[jj][new_range_start:new_range_end])[-2*numoftopvalues:]
                        # print new_range_toploc
                        # for kk in range(numoftopvalues):
                        # pgpt(asarray([(self.DPS.rlowfreq + new_range_start + new_range_toploc[kk])/(4*self.DPS.intervallength)]), asarray([jj]), 7)
                        #  Get the location of the shortest distance in the top power levels
                        #  list within the smaller range.
                        new_mindistances = np.argmin(
                            np.abs(new_range_toploc - range_half_width)
                        )
                        # more_new_mindistances = argmin(abs(more_toploc - range_half_width))
                        # if (more_new_mindistances < new_mindistances):
                        # chosen_one = more_new_mindistances
                        # else:
                        chosen_one = new_mindistances
                        loc = new_range_start + new_range_toploc[chosen_one]
                        if loc <= new_range_end and loc >= new_range_start:
                            correct_recovery_count += 1
                        if plot_track:
                            #  Gives PGPlot the locations for the new_range_start & new_range_end values
                            d = 0
                            # pgpt(asarray([(self.DPS.rlowfreq + new_range_start)/(4*self.DPS.intervallength)]), asarray([jj]), 6)
                            # pgpt(asarray([(self.DPS.rlowfreq + new_range_end)/(4*self.DPS.intervallength)]), asarray([jj]), 6)
                #  Compute new distance values
                rowdistance = oldloc - loc
                fabs_rowdistance = np.fabs(rowdistance)
                if plot_track:
                    #  Gives PGPlot the top power value in the current row in the ii^th path
                    ppgplot.pgpt(
                        np.asarray(
                            [(self.DPS.rlowfreq + loc) / (4 * self.DPS.intervallength)]
                        ),
                        np.asarray([jj]),
                        3,
                    )
                    ppgplot.pgline(
                        np.asarray(
                            [
                                last_plot_tracker[0],
                                (self.DPS.rlowfreq + loc)
                                / (4 * self.DPS.intervallength),
                            ]
                        ),
                        np.asarray([last_plot_tracker[1], jj]),
                    )
                    last_plot_tracker = (
                        (self.DPS.rlowfreq + loc) / (4 * self.DPS.intervallength),
                        jj,
                    )

                #  Compute the running mean distance
                if loc == loc_unmodified:
                    running_mean_distance = (
                        weight * fabs_rowdistance + (1 - weight) * running_mean_distance
                    )
                #  Sum the square of the ii^th distances
                totaldistances[ii] += rowdistance**2.0
                oldloc = loc
            # print correct_recovery_count, recovery_count
        return totaldistances

    # Plots known pulsars labels
    def plot_psrs(self):
        ppgplot.pgsci(2)
        for k, v in list(self.psrs_dict.items()):
            multipliers = np.asarray([4.0, 3.0, 2.0, 1.0, 0.5, 0.3333, 0.25, 0.2])
            freqs = v * multipliers
            for freq, multiplier in zip(freqs, multipliers):
                ppgplot.pgptxt(freq, -5, 0, 0.5, k + "-" + str(multiplier))
        ppgplot.pgsci(1)

    def plot_pt(self):
        ppgplot.pgsci(2)
        for ii in range(len(self.pts)):
            x, y = self.pts[ii]
            ppgplot.pgpt(np.asarray([x]), np.asarray([y]), 8)
            if ii % 2 == 1:
                ppgplot.pgline(
                    np.asarray([self.pts[ii - 1][0], self.pts[ii][0]]),
                    np.asarray([self.pts[ii - 1][1], self.pts[ii][1]]),
                )

    def DPSSubsetplot(self, comdist=0, numoftopvaules=5, m=0, b=0, plot_pt=0):
        plot2d(
            self.dschunk,
            title="Dynamic Spectrum: " + self.DPS.inputfile,
            rangex=[self.DPS.flowfreq, self.DPS.fhifreq],
            labx="Frequency (Hz)",
            laby="Interval",
            image="antigrey",
            id=1,
            aspect=0.66,
            device="/XWIN",
        )
        if comdist == 1:
            print(self.computedistanceECRR(numoftopvaules, 1))
        elif comdist == 2:
            print(self.computedistanceECSU(numoftopvaules, 1))
        elif comdist == 3:
            print(self.computedistance(numoftopvaules, 1))
        self.plot_psrs()

        if 0:  # m + b != 0:
            x1 = self.DPS.flowfreq / 4
            x2 = self.DPS.fhifreq / 4
            print(x1, x2)
            ppgplot.pgline(np.asarray([x1, x2]), np.asarray([m * x1 + b, m * x2 + b]))
            ppgplot.pgline(np.asarray([x1, x2]), np.asarray([40, 40]))
            # plotxy((x1,x2), (40, 40), color = 'green')

        if plot_pt:
            self.plot_pt()
        ppgplot.pgask(0)
        (x, y, button) = ppgplot.pgcurs()
        nextplotpage()

        return str(button), x, y

    def DPSSubsetplottofile(self):
        plot2d(
            self.dschunk,
            title="Dynamic Spectrum: " + self.DPS.inputfile,
            rangex=[self.DPS.flowfreq, self.DPS.fhifreq],
            labx="Frequency (Hz)",
            laby="Interval",
            image="antigrey",
            id=1,
            aspect=0.66,
            device=self.DPS.basefilename + "_" + str(self.DPS.freq * 0.25) + ".ps/CPS",
        )
        self.computedistanceECRR(4, 1)
        print(
            "...candidate found! Plot is",
            self.DPS.basefilename + "_" + str(self.DPS.freq * 0.25) + ".ps",
        )
        closeplot()

    def closeDPSSubsetplot(self):
        closeplot()

    def Booleanize(self, splitvalue=5):
        self.kill_noisey_row()
        self.dschunk = self.dschunk < splitvalue

    def HoughTransformLine(
        self,
        thetaMin=-90 / 180.0 * np.pi,
        thetaMax=+90 / 180.0 * np.pi,
        increment=5 / 180.0 * np.pi,
    ):
        """Given a 2D matrix, return a 2D matrix containing its Hough transform.
                Keyword Arguments:
                thetaMin, thetaMax -- range of angles to use in the computation (radians)
                                      (default -90, 90)
                increment -- size of steps to use going from thetaMin to thetaMax
        `
                The returned matrix will have a shape of:
                  (thetaMax-thetaMin)/increment, (xsize+ysize)*sqrt(2)/2

                Each element in the output matrix consists of the sum of all the
                elements whose transform goes through that element.  Thus, you can
                look for straight lines by looking for the largest value in the
                output matrix.
        """
        self.Booleanize(6.5)

        # Get size of input matrix
        xsize, ysize = self.dschunk.shape
        # Compute number of steps required to go through the angle range
        thetaSteps = int((thetaMax - thetaMin) / increment) + 1

        # For speed, thetaList holds precomputed tuples containing
        # the index of the current angle, and cos/sin() of the angle.
        thetaList = [0] * thetaSteps
        for i in range(thetaSteps):
            thetaList[i] = thetaMin + increment * i
        thetaList = map(
            None,
            list(range(thetaSteps)),
            list(map(np.cos, thetaList)),
            list(map(np.sin, thetaList)),
        )

        # maxsize is the magnitude of the largest possible rho value.
        maxsize = (xsize + ysize) * np.sqrt(2) / 2
        maxsize = int(round(maxsize + 0.5))

        # Create the output matrix
        A = np.zeros((thetaSteps, 2 * maxsize + 1))
        Ax, Ay = A.shape
        # print Ax, Ay
        # Loop over the input matrix elements
        for x in range(xsize):
            for y in range(ysize):
                if self.dschunk[x, y]:
                    # If the element had a non-zero value, compute
                    #     rho = x*cos(theta) + y*sin(theta)
                    # for all values of theta, and add the element's
                    # value to all the affected output elements.
                    value = self.dschunk[x, y]
                    for theta, cos, sin in thetaList:
                        rho = round(x * cos + y * sin)
                        rho = int(rho) + maxsize
                        try:
                            A[theta, rho] = A[theta, rho] + value
                            break
                        except ValueError:
                            print(theta, rho)

        return A

    #  Unlike HoughtTransformLine() this method requires specifying the DPS instead of performing the HT
    #  on the class dschunk.
    def HoughTransform(
        self,
        dps,
        thetaMin=-90 / 180.0 * np.pi,
        thetaMax=+90 / 180.0 * np.pi,
        increment=1 / 180.0 * np.pi,
    ):
        """Given a 2D matrix, return a 2D matrix containing its Hough transform.
        Keyword Arguments:
        thetaMin, thetaMax -- range of angles to use in the computation (radians)
                              (default -90, 90)
        increment -- size of steps to use going from thetaMin to thetaMax

        The returned matrix will have a shape of:
          (thetaMax-thetaMin)/increment, (xsize+ysize)*sqrt(2)/2

        Each element in the output matrix consists of the sum of all the
        elements whose transform goes through that element.  Thus, you can
        look for straight lines by looking for the largest value in the
        output matrix.
        """

        # Get size of input matrix
        xsize, ysize = dps.shape
        # Compute number of steps required to go through the angle range
        thetaSteps = int((thetaMax - thetaMin) / increment) + 1

        # For speed, thetaList holds precomputed tuples containing
        # the index of the current angle, and cos/sin() of the angle.
        thetaList = [0] * thetaSteps
        for i in range(thetaSteps):
            thetaList[i] = thetaMin + increment * i
        thetaList = map(
            None,
            list(range(thetaSteps)),
            list(map(np.cos, thetaList)),
            list(map(np.sin, thetaList)),
        )

        # maxsize is the magnitude of the largest possible rho value.
        maxsize = (xsize + ysize) * np.sqrt(2) / 2
        maxsize = int(round(maxsize + 0.5))

        # Create the output matrix
        A = np.zeros((thetaSteps, 2 * maxsize + 1))
        Ax, Ay = A.shape
        # print Ax, Ay
        # Loop over the input matrix elements
        for x in range(xsize):
            for y in range(ysize):
                if dps[x, y]:
                    # If the element had a non-zero value, compute
                    #     rho = x*cos(theta) + y*sin(theta)
                    # for all values of theta, and add the element's
                    # value to all the affected output elements.
                    value = dps[x, y]
                    for theta, cos, sin in thetaList:
                        rho = round(x * cos + y * sin)
                        rho = int(rho) + maxsize

                        try:
                            A[theta, rho] = A[theta, rho] + value
                            break
                        except ValueError:
                            print(theta, rho)

        return A

    def hough_grid(self, threshold=0):
        """
        hough_grid:
           Slices the dschunk into 24 grids and then runs the hough transform on them.
        """
        self.kill_noisey_row()
        if threshold != 0:
            threshold = self.dschunk.mean() * 2

        dpslen1 = len(self.dschunk)
        dpslen2 = len(self.dschunk[0])

        rstart = 0
        rend = 0
        cstart = self.DPS.rlowfreq
        cend = self.DPS.rhifreq + dpslen2 * 1 / 6
        grid = []
        for ii in range(3):
            for jj in range(5):
                rstart = dsplen1 * ii / 4
                rend = dsplen1 * (ii + 1) / 4
                if jj:
                    cstart += dsplen2 * 1 / 6
                    cend += dpslen2 * 1 / 6
                grid.append(
                    hough_transform(
                        self.dschunk[rstart:rend, cstart:cend], threshold, weighted=True
                    )
                )

        peaks = []
        for ii in range(len(grid)):
            peaks.append(grid[ii].get_peaks(3)[:, 2])

    def hough(self, threshold=0):
        self.kill_noisey_row()
        if threshold != 0:
            threshold = self.dschunk.mean() * 2
        self.ht = hough_transform(self.dschunk, threshold, weighted=True)
        self.peaks = self.ht.get_peaks(3)
        return np.asarray(self.peaks)

    def plot_hough(self, filename=""):
        if filename:
            self.ht.plot(self.peaks, device=filename + "/VCPS")
        else:
            self.ht.plot(self.peaks)
