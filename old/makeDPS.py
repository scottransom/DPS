############################################################################
#
#  Class ::  makeDPS
#
#  Discription: makeDPS is a data structure that contains dynamic
#    spectral data from a pulsar observation in 2D numeric array.
#    Various class methods allow for iteration and retrival of subset
#    2D numeric arrays, as the dynamic spectrium is extremely large.
#    This allows for ease of navigation throughout the dynamic
#    spectrium so that searching algorithms may look for new pulsars
#    hidden within.
#
#  Created on:  2005/07/01
#  Modified on: 2005/07/05
#  Last Modified by:  Mike McCarty
#  Cleaned up by Scott Ransom, May 2007
#  More cleaning/modifying: Tim Pennucci, Summer 2008; new harmonic summing by Scott
############################################################################
import numpy as np
import scipy as spi
import psr_utils as pu
import os, copy, pickle, scipy.io, presto


class makeDPS:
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
        if len(picklefile):
            picklefile = str(picklefile)
            print("")
            self.inputfile = picklefile
            self.basefilename = picklefile[: picklefile.find("_", -15)]
            inf = presto.read_inffile(self.basefilename)
            print("\nInitializing dynamic spectrum on %s" % (self.inputfile))
            self.info = pickle.load(open(picklefile))
            self.dynamicspectrum = self.info[0]
            self.numintervals = self.info[1]
            self.numsamples = self.info[2]
            self.intervallength = self.info[3]
            print(
                "Using pickled array!\n%d intervals\n%d samples per interval"
                % (self.numintervals, self.numsamples)
            )
            # This is not quite right yet (the pickled array doesnt look the same), but neither is interbinning...

        else:
            print("")
            self.inputfile = srcdatfile
            self.basefilename = srcdatfile[: srcdatfile.find(".dat")]
            inffile = self.basefilename + ".inf"  # Not necessary?
            inf = presto.read_inffile(self.basefilename)

            print("\nInitializing dynamic spectrum on %s" % (self.inputfile))

            print("Opening .dat file " + self.inputfile)
            infile = open(self.inputfile)
            # Stat the .dat file to get info on the file
            datinfo = os.stat(srcdatfile)
            print(datinfo[6], "bytes")

            self.numintervals = intervals
            self.obstime = inf.dt * inf.N
            self.numsamples = int(inf.N / self.numintervals)

            # Choose a FFT-friendly number of samples per interval
            moreN = pu.choose_N(self.numsamples)
            lessN = self.choose_N_less(self.numsamples)
            diff1 = 1 - (int(inf.N / moreN) * moreN / float(inf.N))
            diff2 = 1 - (int(inf.N / lessN) * lessN / float(inf.N))
            if forcelessN:
                self.numsamples = lessN
            elif diff2 <= diff1:
                self.numsamples = lessN
            else:
                self.numsamples = moreN
            self.numintervals = int(inf.N / self.numsamples)
            self.intervallength = self.numsamples * inf.dt

            print(
                "\nUsing %d intverals.\nEach interval is approximately %.2f seconds, containing %d samples, yielding %.2f seconds across the whole DPS."
                % (
                    self.numintervals,
                    self.intervallength,
                    self.numsamples,
                    self.intervallength * self.numintervals,
                )
            )
            print(
                "Observation time for total time series is approximately %.2f seconds."
                % (self.obstime)
            )
            self.truncation = 1 - (self.numintervals * self.numsamples) / float(inf.N)
            print(
                "Total time series truncated by %d samples (%d%%) to accomodate number of intervals.\n"
                % (int(self.truncation * inf.N), np.rint(self.truncation * 100))
            )
            if noffdot:
                print("Not searching ffdot plane for max powers...\n")
            else:
                pass

            self.fft_len = self.numsamples / 2
            numr = 200  # what if fft_len/numr != int
            if interbin:
                self.dr = 0.5
            else:
                self.dr = 1
            dz = 2
            numz = 2 * maxz + 1
            lowz = -maxz

            self.data = open(self.basefilename + ".dat")
            self.dynamicspectrum = np.zeros(
                [self.numintervals, self.fft_len / self.dr], dtype=np.float32
            )
            for ii in range(self.numintervals):
                print("Working on interval", ii + 1)
                chunk = scipy.io.fread(self.data, self.numsamples, "f")  # 4-bytes?
                chunk_fft = presto.rfft(chunk)
                if noffdot:
                    self.dynamicspectrum[ii] = abs(chunk_fft) ** 2
                else:
                    for jj in range(0, int(self.fft_len / numr)):
                        ffdot = presto.ffdot_plane(
                            chunk_fft, jj * numr, self.dr, numr, lowz, dz, numz
                        )
                        pffdot = abs(ffdot) ** 2.0
                        self.dynamicspectrum[
                            ii, jj * numr : (jj + 1) * numr
                        ] = pffdot.max(0)
                self.dynamicspectrum[ii] /= self.dynamicspectrum[
                    ii, self.fft_len / 4 :
                ].mean()  # Normalize, when and how?!
                harm = 1
                harmsum = self.harm_fold(self.dynamicspectrum[ii])
                while harm < harms:
                    (harm, powers) = next(harmsum)
                self.dynamicspectrum[ii] = powers
                harmsum.close()  # Is this necessary?
                # self.dynamicspectrum[ii] /= self.dynamicspectrum[ii, self.fft_len/4:].mean() #Normalize, when and how?!
            picklefile = open(
                self.basefilename
                + "_"
                + str(self.numintervals)
                + str(harms)
                + str(1 - noffdot)
                + str(1 - int(self.dr))
                + ".pick",
                "w",
            )
            info = (
                self.dynamicspectrum,
                self.numintervals,
                self.numsamples,
                self.intervallength,
            )
            pickle.dump(info, picklefile, protocol=2)
            picklefile.close()

        self.flowfreq = 0.0
        self.fhifreq = 300 * (1.0 / self.intervallength)
        self.overlap = 0.5
        self.zoom = 1.0
        self.freq = 0
        self.rhifreq = 0
        self.rlowfreq = 0
        self.dslength = len(self.dynamicspectrum[0])
        self.dsstart = 1
        self.dsend = 0

    def harm_fold(self, powers):  # Scott's new harmonic summing routine, use Cython...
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

    def zoomharm(self, harmonic, arr):  # OLD ZOOMHARM
        newarr = np.resize(arr[: len(arr) / harmonic], (harmonic, len(arr) / harmonic))
        return np.resize(
            np.ravel(np.transpose(newarr))[(harmonic - 1) / 2 :], (len(arr),)
        )

    def choose_N_less(
        self, orig_N
    ):  # Altered choose_N from psr_utils to get closest good N LESS than orig_N
        """
        choose_N(orig_N):
            Choose a time series length that is larger than
                the input value but that is highly factorable.
                Note that the returned value must be divisible
                by at least the maximum downsample factor * 2.
                Currently, this is 8 * 2 = 16.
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
        while new_N < orig_N:
            new_N *= 10
        new_N /= 10
        # Finally, compare new_N to the closest power_of_two
        # greater than orig_N.  Take the closest.
        two_N = 2
        while two_N < orig_N:
            two_N *= 2
        two_N /= 2
        if two_N > new_N:
            return two_N
        else:
            return new_N

    def getSubset(self):
        self.rhifreq = int((self.freq + self.zoom) * self.intervallength)
        self.flowfreq = self.rlowfreq * (1.0 / self.intervallength)
        self.fhifreq = self.rhifreq * (1.0 / self.intervallength)
        return copy.copy(self.dynamicspectrum[:, self.rlowfreq : self.rhifreq])

    def getLastHalfSubset(self):
        rmidfreq = self.rlowfreq + int((self.rhifreq - self.rlowfreq) / 2)
        return self.dynamicspectrum[:, rmidfreq : self.rhifreq]

    def nextSubset(self):
        self.freq += self.overlap
        self.rlowfreq = int((self.freq - self.zoom) * self.intervallength)
        if self.rlowfreq < 0:
            self.freq = self.overlap
            self.rlowfreq = 0
            self.dsstart = 1
        else:
            self.dsstart = 0
        self.rhifreq = int((self.freq + self.zoom) * self.intervallength)
        if self.rhifreq >= self.dslength:
            self.rhifreq = self.dslength
            self.freq = (self.rhifreq * (1.0 / self.intervallength)) - self.overlap
            self.dsend = 1
        else:
            self.dsend = 0
        self.flowfreq = self.rlowfreq * (1.0 / self.intervallength)
        self.fhifreq = self.rhifreq * (1.0 / self.intervallength)

    def prevSubset(self):
        self.freq -= self.overlap
        self.rlowfreq = int((self.freq - self.zoom) * self.intervallength)
        if self.rlowfreq < 0:
            self.freq = self.overlap
            self.rlowfreq = 0
            self.dsstart = 1
        else:
            self.dsstart = 0
        self.rhifreq = int((self.freq + self.zoom) * self.intervallength)
        if self.rhifreq > self.dslength:
            self.rhifreq = self.dslength
            self.freq = (self.rhifreq * (1.0 / self.intervallength)) - self.overlap
            self.dsend = 1
        else:
            self.dsend = 0
        self.flowfreq = self.rlowfreq * (1.0 / self.intervallength)
        self.fhifreq = self.rhifreq * (1.0 / self.intervallength)

    def gotoSubset(self, newfreq):
        self.freq = float(newfreq)
        self.rlowfreq = int((self.freq - self.zoom) * self.intervallength)
        if self.rlowfreq < 0:
            self.freq = self.overlap
            self.rlowfreq = 0
            self.dsstart = 1
        else:
            self.dsstart = 0
        self.rhifreq = int((self.freq + self.zoom) * self.intervallength)
        if self.rhifreq > self.dslength:
            self.rhifreq = self.dslength
            self.freq = (self.rhifreq * (1.0 / self.intervallength)) - self.overlap
            self.dsend = 1
        else:
            self.dsend = 0
        self.flowfreq = self.rlowfreq * (1.0 / self.intervallength)
        self.fhifreq = self.rhifreq * (1.0 / self.intervallength)

    def gotoLastSubset(self):
        self.rhifreq = self.dslength
        self.freq = (self.rhifreq * (1.0 / self.intervallength)) - self.overlap
        self.flowfreq = self.rlowfreq * (1.0 / self.intervallength)
        self.fhifreq = self.rhifreq * (1.0 / self.intervallength)
        self.dsend = 1

    def EndofDS(self):
        return self.dsend

    def StartofDS(self):
        return self.dsstart
