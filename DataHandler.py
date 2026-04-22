from dataclasses import dataclass
import re
import math

@dataclass
class TaggerEvent:
    EventNumber:       int
    TripleCoincidence: int
    Timestamp:         float
    DetA:              bool
    DetB:              bool
    DetC:              bool
    DetB_ADC:          int
    DetC_ADC:          int
    DetB_SiPM:         float
    DetC_SiPM:         float
    Deadtime:          float

@dataclass
class StandardEvent:
    EventNumber:   int
    Timestamp:     float
    Coincident:    bool
    ADC:           int
    SiPM:          float
    Deadtime:      float
    Temperature:   float
    Pressure:      float
    

def Detector_detect(datafile):
    print("Opening...")
    with open(datafile, 'r') as f:
        hastag_lines = []
        for (i,line) in enumerate(f):
            if "#######################"in line:
                print("Found # line!")
                hastag_lines.append(i)
                if i > 10 and hastag_lines:
                    return hastag_lines
    if hastag_lines:
        return hastag_lines            
    return -1




def Tagger_parse(startline,file):
        
    print("Parsing tagger data...")
    data_array =[]
    with open(file,'r') as f:
        lines = f.readlines()[startline+1:]
        
        for line in lines:
            normal = re.sub(r'\s+',' ',line.strip())
            parts = normal.split(' ')
            
            if len(parts) != 11:
                print(f"Skipping print error: {line.strip()}")
                continue
            
            try:
                EventNumber = math.trunc(float(parts[0]))
                TripleCoincidence = parts[1]
                Timestamp = float(parts[2])
                DetA, DetB, DetC = (part == "1" for part in parts[3:6])
                DetB_ADC = math.trunc(float(parts[6]))
                DetC_ADC = math.trunc(float(parts[8]))
                DetB_SiPM = float(parts[7])
                DetC_SiPM = float(parts[9])
                Deadtime = float(parts[10])
                data_array.append(TaggerEvent(EventNumber,
                                              TripleCoincidence,
                                              Timestamp,
                                              DetA,
                                              DetB,
                                              DetC,
                                              DetB_ADC,
                                              DetC_ADC,
                                              DetB_SiPM,
                                              DetC_SiPM,
                                              Deadtime))
            except ValueError as e:
                print(f"Error parsing line: {line.strip()} ({e})")
    return data_array




def Standard_parse(startline,file):
 
    print("Parsing standard data...")
    data_array =[]
    with open(file,'r') as f:
        lines = f.readlines()[startline+1:]
        
        for line in lines:
            normal = re.sub(r'\s+',' ',line.strip())
            parts = normal.split(' ')
            
            if len(parts) != 8:
                print(f"Skipping print error: {line.strip()}")
                continue
            
            try:
                EventNumber = math.trunc(float(parts[0]))
                Timestamp = float(parts[1])
                Coincident = (parts[2] == "1")
                ADC = math.trunc(float(parts[3]))
                SiPM = float(parts[4])
                Deadtime = float(parts[5])
                Temperature = float(parts[6])
                Pressure = float(parts[7])
                data_array.append(StandardEvent(EventNumber,
                                                Timestamp,
                                                Coincident,
                                                ADC,
                                                SiPM,
                                                Deadtime,
                                                Temperature,
                                                Pressure))
            except ValueError as e:
                print(f"Error parsing line: {line.strip()} ({e})")
    return data_array 
    
    
def datafile_to_eventarray(filename):
    
    hastag_lines = Detector_detect(filename)
    if hastag_lines == -1:
        print("Data formatting failed! Maybe not a Cosmic Watch file?")
        return -1
    
    detector_line = open(filename, 'r').readlines()[hastag_lines[0]+1]
    if "CosmicWatch" in detector_line:
        print("Data detected!")
        if "Tagger" in detector_line:
            print("Identified as Muon Tagger...")
            return Tagger_parse(hastag_lines[1],filename)
        print("Assuming Standard Cosmic Watch data...")
        return Standard_parse(hastag_lines[1],filename)
    else:
        print("Data formatting failed! Maybe not a Cosmic Watch file?")
        return -1