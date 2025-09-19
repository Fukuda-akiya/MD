"""
This programme performs the clustering of any data based on the threshold

You may execute following command.
Example: python cluster_ver2.py ../Mutlight/a-b.dat mutlight/openA_openB.dat 40 40
"""

# Information
# File:cluster_ver2.py
# Author: Fukuda Akiya
# Date: 2025-04-14
# Description: Perfoming the clustering

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import sys
from scipy.stats import gaussian_kde

def fix_angle(data):
     angle = np.zeros(len(data))
     for i in range(len(data)):
         if data[i] > 90.0:                                                                         
             angle[i] = 180.0 - data[i]                                                             
         else:                                                                                      
             angle[i] = data[i]
 
     return angle
     
def adjust_ang(input_file):
    data = np.genfromtxt(input_file) 
    all_data = np.concatenate((data[:,1], data[:,3]))
    dataA = fix_angle(data[:,1])
    dataB = fix_angle(data[:,3])

    return dataA, dataB

def output(dataA, dataB, thresholdA, thresholdB, output_file):
    frame_dataA =  np.zeros((len(dataA),2))
    frame_dataB =  np.zeros((len(dataB),2))
    frame_cluster1 =  np.zeros((len(dataA),2))
    frame_cluster2 =  np.zeros((len(dataB),2))
    frame = np.zeros(len(dataA))
    
    for i in range(len(dataA)):
        frame[i] = i
        frame_dataA[i] = [int(i), float(dataA[i])]
        frame_dataB[i] = [int(i), float(dataB[i])]
    
    with open(output_file, "w") as fo:
        for i in range(len(dataA)):
            if (frame_dataA[i,1] <= thresholdA) and (frame_dataB[i, 1] <= thresholdB):
                fo.write(str(frame[i]+1) + "\t" + str('{:.2f}'.format(dataA[i])) + "\t" + str('{:.2f}'.format(dataB[i])) + "\n")

def free_energy_estiation(dataA, dataB):
    values = np.vstack([dataA, dataB])
    kde = gaussian_kde(values, bw_method=0.1)

    X, Y = np.meshgrid(np.linspace(0, 80, 400),
                        np.linspace(0, 80, 400))
    positions = np.vstack([X.ravel(), Y.ravel()])
    P = kde(positions).reshape(X.shape)
    threshold = 1e-5
    P_masked = np.where(P > threshold, P, np.nan)    
    """
    # bin 幅を設定
    bin_width = 1.0   # [deg]
    bins = int((80-0)/bin_width)

    hist, xedges, yedges = np.histogram2d(dataA, dataB,
                                          bins=(72,72),
                                          range=[[0,80],[0,80]])  
    # 確率分布に正規化
    P = hist / np.sum(hist)
    """

    # 自由エネルギー (kJ/mol)
    kB = 0.0083145  # kJ/mol/K
    T = 300.0
    F = -kB * T * np.log(P_masked)
    F -= np.nanmin(F)

    # プロット
    contourf_obj = plt.contourf(X, Y, F, levels=30, cmap="viridis")
    plt.scatter(x=53.40, y=53.68, marker="D", c="orange", label='X-ray structure 4YUS', s=100)
    plt.scatter(x=35.88, y=37.39, marker="s", c="orange", label='X-ray structure 8QFG', s=100)
    plt.colorbar(contourf_obj, label="Free energy (kJ/mol)")
    plt.xlabel("Angle A (deg)")
    plt.ylabel("Angle B (deg)")
    #plt.legend(loc='upper right')
    plt.legend(loc='lower left')
    plt.savefig("mutlight/a3_handle_angle_FE_estimation.tif",bbox_inches="tight")
    plt.close()

def plot(dataA, dataB):
    plt.scatter(x=dataA, y=dataB, c='b' )
    #plt.colorbar(label='Frame')
    # Cryst data
    plt.scatter(x=53.40, y=53.68, marker="D", c="orange", label='X-ray structure 4YUS', s=100)
    plt.scatter(x=35.88, y=37.39, marker="s", c="orange", label='X-ray structure 8QFG', s=100)
    plt.xlim(0,80)
    plt.ylim(0,80)
    plt.xlabel('Angle in Monomer A [degree]', fontweight = "bold", fontsize = 11)
    plt.ylabel('Angle in Monomer B [degree]', fontweight = "bold", fontsize = 11)
    plt.xticks(fontweight = "bold", fontsize = 11)
    plt.yticks(fontweight = "bold", fontsize = 11)
    plt.legend(loc='upper right')
    #plt.legend(loc='lower left')
    #plt.savefig("8qfg/a3_handle_angle_density.tif",bbox_inches="tight")
    plt.close()

def usage():
    print('Usage: python cluster_ver2.py <input> <output> <thresholdA> <thresholdB>')
    sys.exit(0)

def main():
    if len(sys.argv) < 5:
        usage()
        sys.exit(1)

    # loading command argument
    input_file = sys.argv[1]
    output_file = sys.argv[2]
    thresholdA = float(sys.argv[3])
    thresholdB = float(sys.argv[4])

    # Adjust angle
    dataA, dataB = adjust_ang(input_file)

    # Output as a text file
    output(dataA, dataB, thresholdA, thresholdB, output_file)

    # Plot cluster
    #plot(dataA, dataB)
    free_energy_estiation(dataA, dataB)

if __name__ == "__main__":
    main()
