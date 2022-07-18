#!/usr/bin/python
import glob, os

datfiles = glob.glob("M62*.dat")
# intervals = [10,20,40]
intervals = [41]
harms = [4, 8]
maxz = [10, 20, 40]


# for file in datfiles:
#    os.system("./make_dps.py -i 20 -d %s"%file)

for interval in intervals:
    for harm in harms:
        for z in maxz:
            os.system(
                "./make_dps.py -i %i -H %i -z %i -I -d M62_Sband_041106_DM113.50.dat"
                % (interval, harm, z)
            )
            os.system(
                "mv M62_Sband_041106_DM113.50_%i%i11.pick M62_Sband_041106_DM113.50_%i%i11%i.pick"
                % (interval, harm, interval, harm, z)
            )

# os.system("./make_dps.py -i 20 -N -d M62_Sband_041106_DM114.00.dat")
os.system("mv *.pick picks")
