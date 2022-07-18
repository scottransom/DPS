#!/usr/bin/python

# To make plots of candidate frequencies in the DPS.  Uses the results from search_dps.
# Written by Tim Pennucci, Summer 2008

from Pgplot import *
from optparse import OptionParser
from view_dps import (
    M28freqs,
    M62freqs,
    Ter5freqs,
    NGC6544freqs,
    NGC6441freqs,
    NGC6440freqs,
)
import numpy as np
import matplotlib.pyplot as plt
import pickle, sys

usage = "Usage: %prog [options]"
parser = OptionParser(usage)
parser.add_option(
    "-t",
    "--threshold",
    action="store",
    dest="threshold",
    help="Set distance threshold.",
)
parser.add_option(
    "-w",
    "--hourglasssize",
    action="store",
    dest="hgsize",
    help="Choose hourglass size.",
)
parser.add_option(
    "-N",
    "--numcands",
    action="store",
    dest="numcands",
    help="Number of candidate plots to make.",
)
(options, args) = parser.parse_args()
resultsfile = str(sys.argv[-1])
basefilename = resultsfile[: resultsfile.find("_results")]
if options.numcands and options.threshold:
    print("Please use either -t or -w option.")
    sys.exit()
else:
    pass
try:
    picklefile = open(basefilename + ".pick")
except IOError:
    print("Cannot find the pickled DPS", basefilename + ".pick")
    sys.exit()
results = pickle.load(open(resultsfile))
dpsstart = results[1]
dpsend = results[2]
results = results[0]
info = pickle.load(picklefile)
dps = info[0]
rbins = info[1]
freqs = info[2]
numintervals = info[3]
numsamples = info[4]
intervallength = info[5]
dr = info[6]
cands = []


def makeplot(freq):
    freqrange = 2  # Range to view in Hz
    step = dr / intervallength
    binrange = freqrange / step
    centerbin = freq / step
    lor = centerbin - binrange / 2
    if lor < 0:
        lor = 0
    hir = centerbin + binrange / 2
    if hir > len(rbins):
        hir = len(rbins) - 1
    chunkdps = dps[:, lor:hir]
    plot2d(
        chunkdps,
        title="Dynamic Spectrum: " + basefilename,
        rangex=(freqs[lor], freqs[hir]),
        rangex2=(-binrange / 2, binrange / 2),
        labx="Spin Frequency (Hz)",
        laby="Interval",
        image="antigrey",
        id=1,
        aspect=0.66,
        device=basefilename + "_%6.3f" % freq + "Hz.ps/CPS",
    )
    for (
        flag
    ) in (
        flags
    ):  # Put markers at frquencies where known pulsars and their harmonics lie.
        if flag > freqs[lor] and flag < freqs[hir]:
            ppgplot.pgsci(13)
            ppgplot.pgpt(np.array([flag]), np.array([0]), 3)
    closeplot()


def known_psrs(freqs):
    flags = []
    harms = list(range(1, 17)) + [32]
    fracs = [1.0, 1.5, 8.0 / 5, 1 / 6.0, 8 / 7.0, 4.0 / 3]
    for freq in freqs:
        for frac in fracs:
            for harm in harms:
                flags.append(freq * frac * harm)
    return flags


def makehist(numbins):
    for i in range(len(results)):
        rrange = results[i].pop("rRange")
        hist = []
        cands = []
        for k, v in results[i].items():
            for r in v:
                if int(freqs[r + dpsstart]) not in cands:
                    if int(freqs[r + dpsstart] - 0.75) not in cands:
                        if int(freqs[r + dpsstart] + 0.75) not in cands:
                            if k > 0:
                                hist.append(np.log10(k))
                            else:
                                hist.append(k)
                            cands.append(int(freqs[r + dpsstart]))
                else:
                    pass
        fig = plt.figure()
        ax = fig.add_subplot(111)
        ax.hist(hist, bins=numbins, log=True)
        ax.set_xlabel("Distance [log(bins)]\nHourglass size: " + rrange)
        ax.set_title("%s" % resultsfile)
        plt.show()


flags = known_psrs(NGC6440freqs)
for i in range(len(results)):
    rrange = int(results[i].pop("rRange"))
    if rrange == int(options.hgsize):
        for k, v in results[i].items():
            if options.threshold:
                if k < int(options.threshold):
                    for r in v:
                        if int(freqs[r + dpsstart]) not in cands:
                            if int(freqs[r + dpsstart] - 0.75) not in cands:
                                if int(freqs[r + dpsstart] + 0.75) not in cands:
                                    cands.append(int(freqs[r + dpsstart]))
                                    makeplot(freqs[r + dpsstart])
            elif options.numcands:
                for r in v:
                    if int(freqs[r + dpsstart]) not in cands:
                        if int(freqs[r + dpsstart] - 0.75) not in cands:
                            if int(freqs[r + dpsstart] + 0.75) not in cands:
                                cands.append(int(freqs[r + dpsstart]))
                                if len(cands) == int(options.numcands):
                                    for cand in cands:
                                        makeplot(cand)
                                    sys.exit()
                                else:
                                    pass
            else:
                print("Need -N or -T option.")
# makehist(100)
