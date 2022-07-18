##############################################################################
# Created by Tim Pennucci, Summer 2008
# harm_fold and choose_N written by Scott Ransom
# Additional input by Ryan Lynch and from Mike McCarty's old code
# Cleanup's post-Tim by Scott
##############################################################################

import numpy as np
import psr_utils as pu
import pickle, scipy.io, presto
from Pgplot import *


def harm_fold(powers):
    """
    harm_fold(powers):
        This is a incoherent harmonic summing generator for the the input
        power array 'powers'.  After initialization, each call to the
        generator increases the number of harmonics summed by a power
        of two.  The first call sums 2 harmonics.  The returned values
        are the number of harmonics summed and the summed harmonics.
        The number of bins in the returned array is the same as in
        the original array.
    """
    fold = 2
    bins = np.arange(len(powers))
    newpowers = powers.copy()  # Copy the original powers (i.e. fold=1)
    while 1:
        # Note:  we only have to sum the harmonics with the odd
        #   numerators since the others were added in the earlier folds
        for harm in np.arange(1, fold, 2):
            frac = float(harm) / float(fold)
            harm_bins = np.round(bins * frac).astype(np.int32)
            newpowers += powers[harm_bins]
        yield (fold, newpowers)
        fold *= 2  # double the number of harmonics in prep for the next call


def choose_N_less(orig_N):
    """
    choose_N_less(orig_N):
        Choose a time series length that is less than
            the input value but that is highly factorable.
            Note that the returned value must be divisible
            by at least the maximum downsample factor * 2.
    """
    # A list of 4-digit numbers that are highly factorable by small primes
    goodfactors = [
        1008,
        1024,
        1056,
        1120,
        1152,
        1200,
        1232,
        1280,
        1296,
        1344,
        1408,
        1440,
        1536,
        1568,
        1584,
        1600,
        1680,
        1728,
        1760,
        1792,
        1920,
        1936,
        2000,
        2016,
        2048,
        2112,
        2160,
        2240,
        2304,
        2352,
        2400,
        2464,
        2560,
        2592,
        2640,
        2688,
        2800,
        2816,
        2880,
        3024,
        3072,
        3136,
        3168,
        3200,
        3360,
        3456,
        3520,
        3584,
        3600,
        3696,
        3840,
        3872,
        3888,
        3920,
        4000,
        4032,
        4096,
        4224,
        4320,
        4400,
        4480,
        4608,
        4704,
        4752,
        4800,
        4928,
        5040,
        5120,
        5184,
        5280,
        5376,
        5488,
        5600,
        5632,
        5760,
        5808,
        6000,
        6048,
        6144,
        6160,
        6272,
        6336,
        6400,
        6480,
        6720,
        6912,
        7040,
        7056,
        7168,
        7200,
        7392,
        7680,
        7744,
        7776,
        7840,
        7920,
        8000,
        8064,
        8192,
        8400,
        8448,
        8624,
        8640,
        8800,
        8960,
        9072,
        9216,
        9408,
        9504,
        9600,
        9680,
        9856,
    ]
    if orig_N < 10000:
        return 0
    # Get the number represented by the first 4 digits of orig_N
    first4 = int(str(orig_N)[:4])
    # Now get the number that is just bigger than orig_N
    # that has its first 4 digits equal to "factor"
    for ii in range(len(goodfactors)):
        if goodfactors[ii] > first4:
            break
    if ii > 0:
        new_N = goodfactors[ii - 1]
    else:
        new_N = goodfactors[ii]
    while new_N <= orig_N:
        new_N *= 10
    new_N /= 10
    # Finally, compare new_N to the closest power_of_two
    # greater than orig_N.  Take the closest.
    two_N = 2
    while two_N <= orig_N:
        two_N *= 2
    two_N /= 2
    if two_N > new_N and two_N < orig_N:
        return two_N
    else:
        return new_N


class DPS:
    """
    class DPS(inputfilenm, numints=30, numharms=4, zmax=20, interbin=True):
        Creates or read a dynamic power spectrum based on a PRESTO
        de-dispersed .dat file.  Allows for specification of the
        number of intervals (numints), number of harmonics to sum
        (numharms, in powers of two), and for an acceleration search
        to be conducted (if zmax>0).  By using fewer intervals and and
        acceleration search in the f-fdot plane, the power lost from
        frequency drift across fourier bins will be recovered and will
        replace the un-accelerated power in the corresponding bin.
        This is done in hope that there will be an increase in
        sensitivity for very compact binaries.  The DPS is packaged in
        a pickle file with other information to be used later
        (i.e. viewing or searching).
    """

    def __init__(self, inputfilenm, numints=30, numharms=4, zmax=20, interbin=True):
        if inputfilenm.endswith(".pick"):  # Read a pickle file
            self.basefilename = inputfilenm[:-5]
            print("Reading DPS from '%s'" % inputfilenm)
            (
                self.DPS,
                self.rbins,
                self.freqs,
                self.numints,
                self.Nint,
                self.Tint,
                self.dr,
            ) = pickle.load(open(inputfilenm))
            print("  numints = %d, Nint = %d" % (self.numints, self.Nint))
            print(
                "  Tobs = %.12g sec, Tint = %.12g sec"
                % (self.Tint * self.numints, self.Tint)
            )
        elif inputfilenm.endswith(".dat"):  # Create from a .dat file
            self.basefilename = inputfilenm[:-4]
            inf = presto.read_inffile(self.basefilename)
            self.numints = numints
            self.T = inf.dt * inf.N
            # Choose a FFT-friendly number of samples per interval
            self.Nint = choose_N_less(inf.N / self.numints)
            self.Tint = self.Nint * inf.dt

            print("Creating DPS from '%s'" % inputfilenm)
            print("  Nobs = %d, Nint = %d" % (inf.N, self.Nint))
            print("  Tobs = %.12g sec, Tint = %.12g sec" % (self.T, self.Tint))

            if zmax > 0:
                print("  Searching ffdot plane to zmax = %d" % zmax)
            if interbin:
                print("  Using interbinning")
            print("  Summing %d harmonics" % numharms)
            self.fft_len = self.Nint / 2

            numr = 200
            if interbin:
                dr = 0.5
            else:
                dr = 1
            self.dr = dr
            dz = 2.0
            numz = 2 * zmax + 1
            lowz = -zmax
            self.mean = 0

            self.data = open(inputfilenm)
            self.DPS = np.zeros(
                (self.numints, int(self.fft_len / dr)), dtype=np.float32
            )
            # Now walk through the input file
            for ii in range(self.numints):
                print("    Working on interval", ii + 1)
                chunk = scipy.io.fread(self.data, self.Nint, "f")  # 4-bytes?
                chunk_fft = presto.rfft(chunk)
                if zmax == 0 and not interbin:
                    self.DPS[ii] = presto.spectralpower(chunk_fft)
                else:
                    for jj in range(int(self.fft_len / (numr * dr))):
                        lor = jj * numr * dr
                        ffdot = presto.ffdot_plane(
                            chunk_fft, lor, dr, numr, lowz, dz, numz
                        )
                        pffdot = np.abs(ffdot) ** 2
                        self.DPS[ii, jj * numr : (jj + 1) * numr] = pffdot.max(0)
                # For normalizing each spectrum, use the median of the 4th 5th of each
                medlo = 3 * len(self.DPS[ii]) / 5
                medhi = 4 * len(self.DPS[ii]) / 5
                norm = norm = 1.0 / (1.442695 * np.median(self.DPS[ii][medlo:medhi]))
                self.DPS[ii] *= norm
                if numharms > 1:  # Sum harmonics if requested
                    harm = 1
                    harmsum = harm_fold(self.DPS[ii])
                    while harm < numharms:
                        (harm, powers) = next(harmsum)
                    self.DPS[ii] = powers

            self.rbins = np.arange(len(self.DPS[0])) * dr
            self.freqs = self.rbins / self.Tint
            picklefilenm = self.basefilename + "_Nint%d_Nharm%d_zmax%d.pick" % (
                self.numints,
                numharms,
                zmax,
            )
            picklefile = open(picklefilenm, "w")
            info = (
                self.DPS,
                self.rbins,
                self.freqs,
                self.numints,
                self.Nint,
                self.Tint,
                self.dr,
            )
            pickle.dump(info, picklefile, protocol=2)
            picklefile.close()

    def view(self, freq, numbins=400, device="/xwin"):
        midr = freq * self.Tint / self.dr
        lor = midr - numbins / 2
        hir = midr + numbins / 2
        chunkdps = self.DPS[:, lor:hir]
        plot2d(
            chunkdps,
            title="DPS: " + self.basefilename,
            rangex=[self.freqs[lor], self.freqs[hir]],
            rangex2=[lor, hir],
            labx="Frequency (Hz)",
            laby="Interval",
            image="antigrey",
            id=1,
            aspect=0.66,
            device=device,
        )
        closeplot()
