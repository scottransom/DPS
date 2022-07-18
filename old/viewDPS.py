#!/usr/bin/python
###Modified by Tim Pennucci, Summer 2008###
from optparse import OptionParser
from searchDPS import *
import copy

usage = "usage: %prog [options]"
parser = OptionParser(usage)
parser.add_option("-f", "--frequency",
                  action="store", dest="frequency", default=716,
                  help="Set initial spin frequency.")
parser.add_option("-i", "--intervals",
                  action="store", dest="intervals", default=20,
                  help="Set number of intervals.")
parser.add_option("-H", "--harms",
                  action="store", dest="harms", default=8,
                  help="Set numer of harmonics to sum in powers of two, else it sums to the next power of two.")
parser.add_option("-z", "--maxz",
                  action="store", dest="maxz", default=20,
                  help="Set number of bins to search in ffdot plane.")
parser.add_option("-N", "--noffdot",
                  action="store_true", dest="noffdot", default=False,
                  help="Do not search ffdot plane and replace with highest power found.")
parser.add_option("-I", "--interbinning",
                  action="store_true", dest="interbin", default=False,
                  help="Interbin when searching the ffdot plane.")
parser.add_option("-F", "--forceintervals",
                  action="store_true", dest="forcelessN", default=False,
                  help="Forces the chosen number of intervals, which otherwise may be decreased.")
parser.add_option("-t", "--dstype",
                  action="store", dest="dstype", default=0,
                  help="Distance scan type (0=none, 1=ECRR, 2=ECSU, 3=default)")
parser.add_option("-d", "--datfile",
                  action="store", dest="datfile",
                  help="Set location of dat file.")
parser.add_option("-p", "--picklefile",
                  action="store", dest="picklefile", default="",
                  help="Set location of pickle file.")

(options, args) = parser.parse_args()

#  Initialize the data set
fftdataset = searchDPS(str(options.datfile),
                       int(options.intervals),
                       int(options.harms),
                       int(options.maxz),
                       int(options.noffdot),
                       int(options.interbin),
                       int(options.forcelessN),
                       str(options.picklefile))

#  Go to specified frequency
fftdataset.goto(float(options.frequency))
scantype = int(options.dstype)

newplots = ",.drutghlcksAap248"
button='' # forward
plot = 0
numoftopvalues = 5
i = 0
j = 0
plot_pt= 0
htplot = 0
points = []
while (1):
    #  Close all open plots
    if plot:
        fftdataset.closeDPSSubsetplot()
    if (button in newplots):
        if (button=='.'):  fftdataset.next()
        if (button==','):  fftdataset.prev()
        if (button=='g'):
            fftdataset.goto(float(raw_input(\
                "Enter the frequency (Hz) to go to:")))
        if (button=='t'):
            numoftopvalues = int(raw_input(\
                "Enter the new number of top values:"))
        if (button=='2'):
            fftdataset.goto(float((fftdataset.DPS.fhifreq+fftdataset.DPS.flowfreq)/2.0*2))
        if (button=='4'):
            fftdataset.goto(float((fftdataset.DPS.fhifreq+fftdataset.DPS.flowfreq)/2.0*4))
        if (button=='8'):
            fftdataset.goto(float((fftdataset.DPS.fhifreq+fftdataset.DPS.flowfreq)/2.0*8))
        if (button=='c'):
            if htplot:
                closeplot()
                htplot = 0
            scantype = 0
            fftdataset.cleardschunk()
        if (button=='k'):
            fftdataset.kill_noisey_row()

        #  Used for testing hough transform
        if (button=='h'):
            HTAccumulator = fftdataset.HoughTransformLine()

            #  First row is nonzero, slice it and then plot it
            HTAnonzero = HTAccumulator#[0:2]
            plot2d(HTAnonzero,
                   title="Dynamic Spectrum HT Accumulator: "+fftdataset.DPS.inputfile,
                   rangex=[0,len(HTAnonzero[0])], labx='Theta',
                   rangey=[0,len(HTAnonzero)], laby='Rho',
                   image='antigrey', id=1, aspect=0.66, device='/XWIN')
            htplot = 1
            tmp = copy.copy(Num.ravel(HTAccumulator))
            tmp.sort()
            HTAccTop = tmp[-5:]

            #  Calculate location of the maximum Accumulator value
            ijindex = Num.argmax(Num.ravel(HTAccumulator))
            i = ijindex / len(HTAccumulator[0])
            if i == 0:
                j = ijindex
            else:
                j = ijindex - len(HTAccumulator[0])
            print ijindex, HTAccumulator.shape, i, j, HTAccumulator[i,j], HTAccTop
            fftdataset.cleardschunk()

        #  Enable point and line plotting
        if button == 's':
            plot_pt = 1
        #  Disable point and line plotting
        if button == 'a':
            plot_pt = 0
            fftdataset.pts = []
        if (button=='p'):
            fftdataset.DPSSubsetplottofile()
        button, x, y = fftdataset.DPSSubsetplot(scantype, numoftopvalues,
                                                i, j, plot_pt)
        #print button, x, y

        if plot_pt:
            fftdataset.pts.append((x, y))

        if button == 'A' and plot_pt:
            points.append((x, y))
            if len(points) == 2:
                slope = (points[0][1] - points[1][1]) / (points[0][0] - points[1][0])
                print "Points : ", points[0], ", ", points[1]
                print "Slope = ", slope
                if slope:
                    print "Fdot = ", 1.0/slope * 100.0/fftdataset.DPS.obstime
                points = []

        if (button=='l'):
            print fftdataset.GridHTSearch()
        plot = 1
        if (button=='d'):  scantype = 3
        if (button=='r'):  scantype = 1
        if (button=='u'):  scantype = 2
    elif (button=='q' or button=='Q'):
        fftdataset.closeDPSSubsetplot()
        exit(0)
    else:
        button = '.'
