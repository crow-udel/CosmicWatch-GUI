import numpy as np
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt
from DataHandler import *

font = {
    "family": "serif",
    "serif": "Computer Modern Roman",
    "weight": 200,
    "size": 12
}

plt.rcParams["font.family"] = "serif"
plt.rcParams["mathtext.fontset"] = "dejavuserif"

mycolors = ['#c70039','#ff5733','#ff8d1a','#ffc300','#eddd53','#add45c','#57c785',
               '#00baad','#2a7b9b','#3d3d6b','#511849','#900c3f','#900c3f']


def plot_ADC_hist(event_array, event_type, bin_num, coincident, ax):
    data = []
    event_mapping = {
        "DetB_ADC": "DetB_ADC",
        "DetC_ADC": "DetC_ADC",
        "DetB_SiPM": "DetB_SiPM",
        "DetC_SiPM": "DetC_SiPM",
        "ADC": "ADC",
        "SiPM": "SiPM",
    }
    if event_type not in event_mapping:
        print(f"Invalid event_type: {event_type}")
        return

    attribute = event_mapping[event_type]

    conditions = {
        "All": lambda e: True,
        "000": lambda e: not(e.DetA or e.DetB or e.DetC),
        "100": lambda e: e.DetA and not(e.DetB or e.DetC),
        "010": lambda e: e.DetB and not(e.DetA or e.DetC),
        "001": lambda e: e.DetC and not(e.DetA or e.DetC),
        "110": lambda e: e.DetA and e.DetB and not(e.DetC),
        "101": lambda e: e.DetA and e.DetC and not(e.DetB),
        "011": lambda e: e.DetB and e.DetC and not(e.DetA),
        "111": lambda e: e.DetA and e.DetB and e.DetC,
        "1":   lambda e: e.TripleCoincidence == "1",
        "A":   lambda e: e.DetA,
        "B":   lambda e: e.DetB,
        "C":   lambda e: e.DetC,
        "AB":  lambda e: e.DetA and e.DetB,
        "AC":  lambda e: e.DetA and e.DetC,
        "BC":  lambda e: e.DetB and e.DetC,
    }
    if coincident not in conditions:
        print(f"Invalid coincident: {coincident}")
        return

    condition = conditions[coincident]
    data = [getattr(event, attribute) for event in event_array if condition(event)]

    print(f"Extracted {len(data)} values for {event_type}")  # Debugging

    if not data:
        print("No data points to plot!")
        return

    # Now, actually plot the histogram
    ax.hist(data, bins=bin_num, color="blue", edgecolor="black")
    ax.set_xlabel(event_type)
    ax.set_ylabel("Count")
    ax.set_title(f"Histogram of {event_type}")