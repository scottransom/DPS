#!/usr/bin/python

#Calls MakeDPS class.
#Written by Tim Pennucci, Summer 2008

from optparse import OptionParser
from MakeDPS import *

usage = "usage: %prog [options]"
parser = OptionParser(usage)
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
parser.add_option("-d", "--datfile",
                  action="store", dest="datfile",
                  help="Set location of dat file.")

(options, args) = parser.parse_args()

#Make DPS
MakeDPS(str(options.datfile), int(options.intervals), int(options.harms), int(options.maxz), int(options.noffdot), int(options.interbin), int(options.forcelessN),)

