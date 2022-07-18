#!/usr/bin/python

# To make plots of candidate frequencies in the DPS.  Uses the results from search_dps.
# Written by Tim Pennucci, Summer 2008

from Pgplot import *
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

make = 1
zdist = 2.576
highzdist = 5.0
zsigns = 1.0
highzsigns = 3.0
resultsfile = str(sys.argv[-1])
basefilename = resultsfile[: resultsfile.find("_results")]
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
distlist = []
signslist = []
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
    if hir >= len(rbins):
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


def makehist(numbinsdist, numbinssigns):
    disthist = []
    signshist = []
    for i in range(len(results)):
        if results[i][1] > 0:
            disthist.append(np.log10(results[i][1]))
        else:
            disthist.append(results[i][1])
    fig = plt.figure()
    ax = fig.add_subplot(111)
    ax.hist(disthist, bins=numbinsdist, log=True)
    ax.set_xlabel("Distance [log(bins)]")
    ax.set_title("%s" % resultsfile)
    plt.show()
    for i in range(len(results)):
        if results[i][2] > 0:
            signshist.append(np.log10(results[i][2]))
        else:
            signshist.append(results[i][2])
    fig = plt.figure()
    ax = fig.add_subplot(111)
    ax.hist(signshist, bins=numbinssigns, log=True)
    ax.set_xlabel("Number of sign switches [log(bins)]")
    ax.set_title("%s" % resultsfile)
    plt.show()


def uniq(list):  # return same-order list of unique entries; from internet
    set = {}
    return [set.setdefault(e, e) for e in list if e not in set]


flags = known_psrs(M62freqs)
for i in range(len(results)):
    distlist.append(results[i][1])
    signslist.append(results[i][2])
distmu = np.mean(np.asarray(distlist))
distsig = (np.mean((np.asarray(distlist)) ** 2) - (distmu) ** 2) ** 0.5
distthreshold = distmu - (zdist * distsig)
signsmu = np.mean(np.asarray(signslist))
signssig = (np.mean((np.asarray(signslist)) ** 2) - (signsmu) ** 2) ** 0.5
signsthreshold = signsmu - (zsigns * signssig)
hidistthresh = distmu - (highzdist * distsig)
hisignsthresh = signsmu - (highzsigns * signssig)
print(distthreshold, signsthreshold)
for i in range(len(results)):
    l = results[i][0]
    d = results[i][1]
    s = results[i][2]
    if (
        d < distthreshold
        and d > 100
        and s < signsthreshold
        and s > 0
        and freqs[l + dpsstart] < 3000
    ):
        cands.append(freqs[l + dpsstart])
    #    elif d > signmu and s < hisignthresh:
    #        cands.append(freqs[l+dpsstart])
    elif s < hisignsthresh and s > 0 and d > 50 and freqs[l + dpsstart] < 3000:
        cands.append(freqs[l + dpsstart])
    else:
        pass
cands = uniq(cands)
final = []
finalcands = []
for i in cands:
    if int(round(i)) not in final:
        if int(round(i + 0.5)) not in final:
            if int(round(i - 0.5)) not in final:
                final.append(int(i))
                finalcands.append(i)
finalcands = uniq(finalcands)
for i in finalcands:
    makeplot(i)
if make:
    makehist(100, 25)
else:
    pass
