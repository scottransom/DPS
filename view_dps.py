#!/usr/bin/python

# For manual browsing through a dynamic power spectrum
# Written by Tim Pennucci, Summer 2008

from Pgplot import *
import numpy as np
import pickle, sys

M28freqs = [
    327.4056075508834169,
    152.7495212482211855,
    240.4838246702626918,
    12.5257671639511994,
    184.5313224481820953,
    407.9709497374751663,
    169.2316820834015516,
    216.0100728384641684,
    247.5437511352677404,
]
M62freqs = [
    190.7826696499400043,
    278.2529551932399841,
    65.6784362719375,
    146.29420258592327285,
    309.2397161956882314,
    435.7816782638977315,
]
Ter5freqs = [
    172.77006244180987,
    195.32345708908997,
    196.58303727385101,
    716.3555603628547,
    273.32954605712172,
    302.63192302242652,
    224.81852033294689,
    201.40386232793475,
    86.481636905938856,
    118.5382530580298,
    212.13512385763229,
    455.00044725943388,
    180.50079598840847,
    46.142767503794786,
    203.00917095696113,
    104.49109402698129,
    12.447419932541996,
    336.73962872051953,
    445.49372296457602,
    280.14573151598319,
    115.38146573877505,
    596.43542519923403,
    578.49622501473357,
    355.64473545934237,
    198.86473488863422,
    163.48850307082927,
    141.14510643090327,
    304.01409093584067,
    482.50786092993945,
    237.8018460689284,
    333.41576709992694,
    488.24337627605951,
    406.07642482113732,
]
NGC6440freqs = [
    3.4649699472461357,
    59.6654182225442895,
    160.5927098381564235,
    74.0970144883140733,
    61.4854765288578804,
    263.5998326930547933,
]
NGC6441freqs = [
    8.9605062477250694,
    164.6214621217008585,
    37.6383042425657166,
    194.5549223256936671,
]
NGC6517freqs = [
    139.3608849994877232,
    34.5284367085415411,
    267.4726750770873878,
    236.6005983858256627,
    194.22915964995192,
]
NGC6544freqs = [326.8562625279606095, 238.891543]
flags = []


def goto(freq):
    freqrange = 2  # Range to view in Hz
    step = dr / intervallength
    binrange = freqrange / step
    centerbin = freq / step
    lor = centerbin - binrange / 2
    hir = centerbin + binrange / 2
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
        device="/XWIN",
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


def makeplot(freq):
    freqrange = 2  # Range to view in Hz
    step = dr / intervallength
    binrange = freqrange / step
    centerbin = freq / step
    lor = centerbin - binrange / 2
    hir = centerbin + binrange / 2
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


def gotoharms(freq):
    harms = [2.0, 4.0, 8.0]
    #    harms = [0.5, 1.0/3, 0.25, 0.125, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
    for harm in harms:
        try:
            goto(freq * harm)
        except IndexError:
            print("This harmonic (%i) is out of bounds." % (int(harm)))


#    goto(freq*16)


def known_psrs(freqs):
    flags = []
    harms = list(range(1, 17)) + [32]
    fracs = [1.0, 1.5, 8.0 / 5, 1 / 6.0, 8 / 7.0, 4.0 / 3]
    for freq in freqs:
        for frac in fracs:
            for harm in harms:
                flags.append(freq * frac * harm)
    return flags


if __name__ == "__main__":
    picklefile = str(sys.argv[1])
    basefilename = picklefile[: picklefile.find(".pick")]
    info = pickle.load(open(picklefile))
    dps = info[0]
    rbins = info[1]
    freqs = info[2]
    numintervals = info[3]
    numsamples = info[4]
    intervallength = info[5]
    dr = info[6]
    print(
        "Using pickled array!\n%d intervals\n%d samples per interval"
        % (numintervals, numsamples)
    )
    print("\nInitializing dynamic spectrum on %s" % (picklefile))
    flags = known_psrs(Ter5freqs)
    while 1:
        freq = float(input("\nEnter spin frequency (Hz): "))
        goto(freq)
        gotoharms(freq)
#        makeplot(freq)
#    for freq in M28freqs:
#        goto(freq)
#        gotoharms(freq)
#    for freq in M62freqs:
#        goto(freq)
#        gotoharms(freq)
#    for freq in Ter5freqs:
#        goto(freq)
#        gotoharms(freq)
