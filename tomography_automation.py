"""
Filename: tomography_automation
Author: Christopher Ferrari Negraes
Created: 2026-06-29
Modified: 2026-08-20
Description: Controls and synchronizes Thorlabs/Elliptec piezoelectric motor rotation mounts, 
Swabian Instruments time tagger, 
and Laser Components photon counters
to collect projection measurement data for quantum state tomography on a polarization entangled photon pair.
"""
import numpy as np
import itertools
from datetime import datetime
from thorlabs_elliptec import ELLx
from Swabian import TimeTagger as TT

# Set up rotation mounts 
# Note: Ensure home for each mount is set to have the fast axis oriented at the 12 o'clock position
mount1 = ELLx(serial_port="COM4", device_id=1) # Ensure you have the correct COM port connection
mount2 = ELLx(serial_port=mount1, device_id=2)
mount3 = ELLx(serial_port=mount1, device_id=3)
mount4 = ELLx(serial_port=mount1, device_id=4)

# Set up the time tagger and select the channels used
n = 2 # Number of channels (detectors) used
tagger = TT.createTimeTagger()
input_channels = tagger.getChannelList(TT.ChannelEdge.Rising)[:n]

# Set the trigger level voltage for each channel
v = 0.3 # Trigger level voltage (in V)
for ch in input_channels:
     tagger.setTriggerLevel(ch, v) 

# Create a virtual channel for coincidences between the n detectors
ORDER = n
coin_window = 200 # The time window within which a click across detectors is counted as a coincidence (in ps)
groups = list(itertools.combinations(input_channels, ORDER))
coincidences_vchannels = TT.Coincidences(tagger, groups, coincidenceWindow=coin_window)
channels = [*input_channels, *coincidences_vchannels.getChannels()]

# Project the 16 polarization states and measure the number of coincidences in a fixed amount of time for each
# Note: The experimental implementation generates a projection on each photon with, in order, a QWP, HWP, PBS (transmitting H polarization)
bsize = 1e12 # Bin size for coincidence count measurements (in ps)
bnum = 15 # Total number of bins for one projective measurement
sampletime = bsize*bnum # Integration time for the coincidence count measurement of one projection (in ps)
counting = TT.Counter(tagger, channels, bsize, bnum)
coin_counts = np.zeros(16) # 1D array to hold the coincidence count values for each projection

### Projection 1 -- H, H
print("Projection 1")
print("------------")
mount1.home(direction=0,blocking=True)
print(f"QWP1: {mount1.get_position()}°")
mount2.home(direction=0,blocking=True)
print(f"HWP1: {mount2.get_position()}°")
mount3.home(direction=0,blocking=True)
print(f"QWP2: {mount3.get_position()}°")
mount4.home(direction=0,blocking=True)
print(f"HWP2: {mount4.get_position()}°")

counting.startFor(sampletime)
counting.waitUntilFinished()
counts1 = counting.getData()
coincidences1 = counts1[2]
print(coincidences1)
avg_coin1 = np.mean(coincidences1)
coin_counts[0] += avg_coin1
print(f"Average coincidence count per time bin: {avg_coin1:.2f}")
print("------------")

### Projection 2 -- H, V
print("Projection 2")
print("------------")
print(f"QWP1: {mount1.get_position()}°")
print(f"HWP1: {mount2.get_position()}°")
print(f"QWP2: {mount3.get_position()}°")
mount4.move_absolute(45,blocking=True)
print(f"HWP2: {mount4.get_position()}°")

counting.startFor(sampletime)
counting.waitUntilFinished()
counts2 = counting.getData()
coincidences2 = counts2[2]
print(coincidences2)
avg_coin2 = np.mean(coincidences2)
coin_counts[1] += avg_coin2
print(f"Average coincidence count per time bin: {avg_coin2:.2f}")
print("------------")

### Projection 3 -- V, V
print("Projection 3")
print("------------")
print(f"QWP1: {mount1.get_position()}°")
mount2.move_absolute(45,blocking=True)
print(f"HWP1: {mount2.get_position()}°")
print(f"QWP2: {mount3.get_position()}°")
print(f"HWP2: {mount4.get_position()}°")

counting.startFor(sampletime)
counting.waitUntilFinished()
counts3 = counting.getData()
coincidences3 = counts3[2]
print(coincidences3)
avg_coin3 = np.mean(coincidences3)
coin_counts[2] += avg_coin3
print(f"Average coincidence count per time bin: {avg_coin3:.2f}")
print("------------")

### Projection 4 -- V, H
print("Projection 4")
print("------------")
print(f"QWP1: {mount1.get_position()}°")
print(f"HWP1: {mount2.get_position()}°")
print(f"QWP2: {mount3.get_position()}°")
mount4.home(direction=1,blocking=True) # direction = 1 is counter clockwise!! (useful fact to minimize rotation distance between projections)
print(f"HWP2: {mount4.get_position()}°")

counting.startFor(sampletime)
counting.waitUntilFinished()
counts4 = counting.getData()
coincidences4 = counts4[2]
print(coincidences4)
avg_coin4 = np.mean(coincidences4)
coin_counts[3] += avg_coin4
print(f"Average coincidence count per time bin: {avg_coin4:.2f}")
print("------------")

### Projection 5 -- R, H

print("Projection 5")
print("------------")
print(f"QWP1: {mount1.get_position()}°")
mount2.move_absolute(22.5,blocking=True)
print(f"HWP1: {mount2.get_position()}°")
print(f"QWP2: {mount3.get_position()}°")
print(f"HWP2: {mount4.get_position()}°")

counting.startFor(sampletime)
counting.waitUntilFinished()
counts5 = counting.getData()
coincidences5 = counts5[2]
print(coincidences5)
avg_coin5 = np.mean(coincidences5)
coin_counts[4] += avg_coin5
print(f"Average coincidence count per time bin: {avg_coin5:.2f}")
print("------------")

### Projection 6 -- R, V
print("Projection 6")
print("------------")
print(f"QWP1: {mount1.get_position()}°")
print(f"HWP1: {mount2.get_position()}°")
print(f"QWP2: {mount3.get_position()}°")
mount4.move_absolute(45,blocking=True)
print(f"HWP2: {mount4.get_position()}°")

counting.startFor(sampletime)
counting.waitUntilFinished()
counts6 = counting.getData()
coincidences6 = counts6[2]
print(coincidences6)
avg_coin6 = np.mean(coincidences6)
coin_counts[5] += avg_coin6
print(f"Average coincidence count per time bin: {avg_coin6:.2f}")
print("------------")

### Projection 7 -- D, V
print("Projection 7")
print("------------")
mount1.move_absolute(45,blocking=True)
print(f"QWP1: {mount1.get_position()}°")
print(f"HWP1: {mount2.get_position()}°")
print(f"QWP2: {mount3.get_position()}°")
print(f"HWP2: {mount4.get_position()}°")

counting.startFor(sampletime)
counting.waitUntilFinished()
counts7 = counting.getData()
coincidences7 = counts7[2]
print(coincidences7)
avg_coin7 = np.mean(coincidences7)
coin_counts[6] += avg_coin7
print(f"Average coincidence count per time bin: {avg_coin7:.2f}")
print("------------")

### Projection 8 -- D, H
print("Projection 8")
print("------------")
print(f"QWP1: {mount1.get_position()}°")
print(f"HWP1: {mount2.get_position()}°")
print(f"QWP2: {mount3.get_position()}°")
mount4.home(direction=1,blocking=True)
print(f"HWP2: {mount4.get_position()}°")

counting.startFor(sampletime)
counting.waitUntilFinished()
counts8 = counting.getData()
coincidences8 = counts8[2]
print(coincidences8)
avg_coin8 = np.mean(coincidences8)
coin_counts[7] += avg_coin8
print(f"Average coincidence count per time bin: {avg_coin8:.2f}")
print("------------")

### Projection 9 -- D, R
print("Projection 9")
print("------------")
print(f"QWP1: {mount1.get_position()}°")
print(f"HWP1: {mount2.get_position()}°")
print(f"QWP2: {mount3.get_position()}°")
mount4.move_absolute(22.5,blocking=True)
print(f"HWP2: {mount4.get_position()}°")

counting.startFor(sampletime)
counting.waitUntilFinished()
counts9 = counting.getData()
coincidences9 = counts9[2]
print(coincidences9)
avg_coin9 = np.mean(coincidences9)
coin_counts[8] += avg_coin9
print(f"Average coincidence count per time bin: {avg_coin9:.2f}")
print("------------")

### Projection 10 -- D, D
print("Projection 10")
print("------------")
print(f"QWP1: {mount1.get_position()}°")
print(f"HWP1: {mount2.get_position()}°")
mount3.move_absolute(45,blocking=True)
print(f"QWP2: {mount3.get_position()}°")
print(f"HWP2: {mount4.get_position()}°")

counting.startFor(sampletime)
counting.waitUntilFinished()
counts10 = counting.getData()
coincidences10 = counts10[2]
print(coincidences10)
avg_coin10 = np.mean(coincidences10)
coin_counts[9] += avg_coin10
print(f"Average coincidence count per time bin: {avg_coin10:.2f}")
print("------------")

### Projection 11 -- R, D
print("Projection 11")
print("------------")
mount1.home(direction=1,blocking=True)
print(f"QWP1: {mount1.get_position()}°")
print(f"HWP1: {mount2.get_position()}°")
print(f"QWP2: {mount3.get_position()}°")
print(f"HWP2: {mount4.get_position()}°")

counting.startFor(sampletime)
counting.waitUntilFinished()
counts11 = counting.getData()
coincidences11 = counts11[2]
print(coincidences11)
avg_coin11 = np.mean(coincidences11)
coin_counts[10] += avg_coin11
print(f"Average coincidence count per time bin: {avg_coin11:.2f}")
print("------------")

### Projection 12 -- H, D
print("Projection 12")
print("------------")
print(f"QWP1: {mount1.get_position()}°")
mount2.home(direction=1,blocking=True)
print(f"HWP1: {mount2.get_position()}°")
print(f"QWP2: {mount3.get_position()}°")
print(f"HWP2: {mount4.get_position()}°")

counting.startFor(sampletime)
counting.waitUntilFinished()
counts12 = counting.getData()
coincidences12 = counts12[2]
print(coincidences12)
avg_coin12 = np.mean(coincidences12)
coin_counts[11] += avg_coin12
print(f"Average coincidence count per time bin: {avg_coin12:.2f}")
print("------------")

### Projection 13 -- V, D
print("Projection 13")
print("------------")
print(f"QWP1: {mount1.get_position()}°")
mount2.move_absolute(45,blocking=True)
print(f"HWP1: {mount2.get_position()}°")
print(f"QWP2: {mount3.get_position()}°")
print(f"HWP2: {mount4.get_position()}°")

counting.startFor(sampletime)
counting.waitUntilFinished()
counts13 = counting.getData()
coincidences13 = counts13[2]
print(coincidences13)
avg_coin13 = np.mean(coincidences13)
coin_counts[12] += avg_coin13
print(f"Average coincidence count per time bin: {avg_coin13:.2f}")
print("------------")

### Projection 14 -- V, L
print("Projection 14")
print("------------")
print(f"QWP1: {mount1.get_position()}°")
print(f"HWP1: {mount2.get_position()}°")
mount3.move_absolute(90,blocking=True)
print(f"QWP2: {mount3.get_position()}°")
print(f"HWP2: {mount4.get_position()}°")

counting.startFor(sampletime)
counting.waitUntilFinished()
counts14 = counting.getData()
coincidences14 = counts14[2]
print(coincidences14)
avg_coin14 = np.mean(coincidences14)
coin_counts[13] += avg_coin14
print(f"Average coincidence count per time bin: {avg_coin14:.2f}")
print("------------")

### Projection 15 -- H, L
print("Projection 15")
print("------------")
print(f"QWP1: {mount1.get_position()}°")
mount2.home(direction=1,blocking=True)
print(f"HWP1: {mount2.get_position()}°")
print(f"QWP2: {mount3.get_position()}°")
print(f"HWP2: {mount4.get_position()}°")

counting.startFor(sampletime)
counting.waitUntilFinished()
counts15 = counting.getData()
coincidences15 = counts15[2]
print(coincidences15)
avg_coin15 = np.mean(coincidences15)
coin_counts[14] += avg_coin15
print(f"Average coincidence count per time bin: {avg_coin15:.2f}")
print("------------")

### Projection 16 -- R, L
print("Projection 16")
print("------------")
print(f"QWP1: {mount1.get_position()}°")
mount2.move_absolute(22.5,blocking=True)
print(f"HWP1: {mount2.get_position()}°")
print(f"QWP2: {mount3.get_position()}°")
print(f"HWP2: {mount4.get_position()}°")

counting.startFor(sampletime)
counting.waitUntilFinished()
counts16 = counting.getData()
coincidences16 = counts16[2]
print(coincidences16)
avg_coin16 = np.mean(coincidences16)
coin_counts[15] += avg_coin16
print(f"Average coincidence count per time bin: {avg_coin16:.2f}")

print("------------")
print(f"Projection Measurement Data: {coin_counts}")

# Save the projection measurement data as a txt file
current_time = datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
np.savetxt("C:/Users/LabPC3cadpass/Documents/Christopher/Entangled Pair Source/State Tomography/Tomography Data/Projection Data/" + f"projection_data{current_time}", coin_counts, delimiter=",") # Obviously this filepath wouldn't apply to you
print("Successfully saved as " + f"projection_data{current_time}")