import numpy as np
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt
from dataclasses import dataclass
import re
import math

@dataclass
class Event:
    DetB_peak: int
    DetC_peak: int
    DetA: bool
    DetB: bool
    DetC: bool

def gaussian(x,a,mu,sigma):
    return a*np.exp(-((x-mu)**2)/(2*sigma**2))

def dataline_start(file):
    print("Opening...")
    with open(file, 'r') as f:
        for (i,line) in enumerate(f):
            if "#######################"in line:
                print("Found data!")
                return i
    return -1

def data_parse(startline,file):
    print("Parsing data...")
    data_array =[]
    with open(file,'r') as f:
        lines = f.readlines()[startline+1:]
        
        for line in lines:
            normal = re.sub(r'\s+',' ',line.strip())
            parts = normal.split(' ')
            
            if len(parts) != 5:
                print(f"Skipping print error: {line.strip()}")
                continue
            
            try:
                DetB_peak = math.trunc(float(parts[0]))
                DetC_peak = math.trunc(float(parts[1]))
                DetA, DetB, DetC = (part == "1" for part in parts[2:])
                data_array.append(Event(DetB_peak,DetC_peak,DetA,DetB,DetC))
            except ValueError as e:
                print(f"Error parsing line: {line.strip()} ({e})")
    return data_array

filename = input("Filename:")

data_start = dataline_start(filename)

events = data_parse(data_start,filename)
print("Data parsed!")

tot_x = []
for event in events:
    if (event.DetB):
        tot_x.append(event.DetB_peak)

con_x = []
for event in events:
    if (event.DetB and event.DetC):# and event.DetA):
        con_x.append(event.DetB_peak)
print("Analyzing data...")
plt.hist(tot_x,bins=100)
n,bins,patches=plt.hist(con_x,bins=100,label='DetB Coincidence Data')

bin_centers = (bins[:-1] + bins[1:]) / 2

x_fit = bin_centers
y_fit = n

popt,pcov = curve_fit(gaussian,x_fit,y_fit,p0=[np.max(y_fit),np.mean(con_x),np.std(con_x)])

print("\nOptimized parameters:")
print("Amplitude: "+ str(popt[0]) + "\nMean: " + str(popt[1]) + "\nStdev: " + str(popt[2]))
print("\nCovariance Matrix:")
print(pcov)

plt.plot(x_fit,gaussian(x_fit,*popt),label='Gaussian Fit')
plt.show()