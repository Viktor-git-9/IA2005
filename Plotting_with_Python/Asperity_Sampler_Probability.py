#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jul  1 16:32:52 2026

@author: viktor
"""
# %% Import what's needed

import numpy as np
import matplotlib.pyplot as plt
plt.ioff() # turn off interactive plotting
import numpy.random as rand
from plotting.plotContour import plotContours, plotSingleContour # import plotting functions
import os

# %% Define functions to build asperity map and make a cumulative plot

# create an asperity on a grid with specified location, radius, and value
def createAsperity(DcMap, asperityDc, asperityRadius, asperityLocation):  
    for i in range(int(asperityLocation[0]-asperityRadius)-1, int(asperityLocation[0]+asperityRadius)+1, 1):
        for j in range(int(asperityLocation[1]-asperityRadius)-1, int(asperityLocation[1]+asperityRadius)+1, 1):
            rad = np.sqrt((i-asperityLocation[0])**2 + (j-asperityLocation[1])**2)
            if rad <= asperityRadius:
                if DcMap[i,j] > asperityDc:
                    DcMap[i,j] = asperityDc
                    
    return DcMap
    

# create an asperity map by placing many asperities on a grid. No cuts at the boundaries allowed
def DcMapGenerator(ixmax, DcVals, radii, coverRatioLimit, homogenization = False):
    backgroundVal = 1000
    homoVal       = 0.3 # if desired, distribution is homogenized to this value
    DcMap = np.zeros((ixmax, ixmax)) + backgroundVal # fill with background value
    X0    = []
    Y0    = []
    ratioReached = 0
    radii = np.sort(radii)[::-1]
    DcVals = np.sort(DcVals)[::-1]
    
    for irad, rad in enumerate(radii):
        #print(f"Placing asperity {irad} out of {len(radii)}")
        asperityDc = DcVals[irad]
        check = 0
        skipCount = 0
        while check == 0:
            proposedLocation = rand.uniform(0, ixmax, 2)
            if proposedLocation[0] - rad < 1 or proposedLocation[0] + rad > ixmax or proposedLocation[1] - rad < 1 or proposedLocation[1] + rad > ixmax:
                skipCount = skipCount + 1
            else:
                location = proposedLocation
                DcMap = createAsperity(DcMap, asperityDc, rad, location)
                check = 1
                X0.append(proposedLocation[0])
                Y0.append(proposedLocation[1])
                
        coverInfo = findBreakableArea(DcMap, backgroundVal)
        crackDensity = findCrackDensity(DcMap, radii, backgroundVal)
        if coverInfo[1] >= coverRatioLimit:
            ratioReached = 1
            break
        
    X0 = np.array(X0)
    Y0 = np.array(Y0)
    
    if homogenization == True: #if desired, generate homogeneous friction
        DcMap[:,:] = homoVal
        
    return DcMap, X0, Y0, ratioReached, irad, coverInfo[1], crackDensity

def stressFieldGenerator(ixmax, X0, Y0, radii, stressParams):
    # for the actual stress field, values are given in MPa
    # so the values from stressParams are divided by 1e6.
    stressParams = stressParams * 1e-6
    backgroundVal = stressParams[0]
    linearStressFunction = lambda r: backgroundVal - 2/45 * r
    stressField = np.zeros((ixmax, ixmax)) + backgroundVal
    
    for irad, aspRad in enumerate(radii):
        #stressVal = rand.normal(backgroundVal, 0.25*backgroundVal)
        #stressVal = linearStressFunction(aspRad)
        stressVal = backgroundVal
        
        for i in range(int(X0[irad]-aspRad)-1, int(X0[irad]+aspRad)+1, 1):
            for j in range(int(Y0[irad]-aspRad)-1, int(Y0[irad]+aspRad)+1, 1):
                rad = np.sqrt((i-X0[irad])**2 + (j-Y0[irad])**2)
                if rad <= aspRad:
                    #if stressField[i,j] > stressVal:
                    stressField[i,j] = stressVal
                    
    return stressField
        
        

# make a cumulative loglog plot of some data
def plotHistoCum(data, bins, figLabels = None, figTitle = None, figSubTitle = None, bVal = None):
    fig = plt.figure(figsize=(6, 8))
    ax = fig.add_subplot(1,1,1)
    ax.ecdf(data, complementary=True)
    ax.set_yscale("log", base=10)
    
    fig.supxlabel(figLabels[0])
    fig.supylabel(figLabels[1])
    
    if figTitle != 'None':
        fig.suptitle(figTitle, fontsize=16)
        plt.title(figSubTitle, fontsize = 12)
        
    #Add text
    if bVal != 'None':
        ax.text(
            0.5, 0.8,
            f"MLE b-value estimation: {bVal}",
            transform=ax.transAxes,
            fontsize=8,
            verticalalignment='top')
        
    plt.grid()
    return ax

# find total area covered by asperities
def findBreakableArea(dataMap, backgroundValue):
    totalArea      = dataMap.size
    backgroundArea = np.sum(np.count_nonzero(dataMap == backgroundValue))
    breakableArea  = totalArea - backgroundArea
    areaRatio = breakableArea/totalArea
    
    return breakableArea, areaRatio

def findCrackDensity(dataMap, radii, backgroundValue):
    totalArea = dataMap.size
    rho = 1/totalArea * np.sum(radii**2)
    return rho
      

# calculate MLE estimation for the b-value
def MLE_b_value(magnitudes, cutoffMagnitude):
    MLE_b = np.log10(np.exp(1))/(np.mean(magnitudes) - cutoffMagnitude)
    MLE_b = MLE_b * (len(magnitudes) - 1)/len(magnitudes) # small sample bias correction
    MLE_a = np.log10(len(magnitudes)) + MLE_b * cutoffMagnitude # get a from MLE estimation for b
    
    return MLE_b, MLE_a

def S_value(tau_ini, tau_yield, tau_resi):
    S = (tau_yield - tau_ini) / (tau_ini - tau_resi)
    return S

def saveAsperities(X0, Y0, R, Rinis, RinisAlt, outDir, r_cutoff = None):
    """
    X0, Y0, R, Rinis : arrays sorted largest -> smallest radius
    r_cutoff : if given, only asperities with R <= r_cutoff are written
           to the trigger list. If None, all asperities are triggered.
    """

    # Full ensemble: always saved, with a trigger flag
    triggered = np.ones_like(R, dtype=bool) if r_cutoff is None else (R <= r_cutoff)
    
    X0[triggered].tofile(savePath + fileIndex + "/X0.bin")
    Y0[triggered].tofile(savePath + fileIndex + "/Y0.bin")
    Rinis[triggered].tofile(savePath + fileIndex + "/Rinis.bin")
    RinisAlt[triggered].tofile(savePath + fileIndex + "/RinisAlt.bin")
    
    asperityCount = len(X0[triggered])
    np.savetxt(savePath + fileIndex + "/asperityCount.txt", [asperityCount], delimiter=',')
    
    if r_cutoff is not None:
        print(f"Preparing {asperityCount} trigger asperities with radius below {r_cutoff}.")
    

# %% Setup constants and functions

savePath = "/home/viktor/Dokumente/Doktor/ENS_BRGM/Code/IA2005/Plotting_with_Python/savedDcMaps/test/"
asperityCount = 65 # how many asperities are to be placed
b = 1.5 # b-value of underlying magnitude distribution. To be recovered by the samples!
r_c = 20 # minimum asperity radius in meter (default 20m). Divide by 4 to get element count
r_max = 400 # radius above which asperities are corrected (default 400m)
stressParams = np.array([2.5e6, 5e6, 0]) # [MPa], parameters of linear slip weakening: initial, yield, residual
S_value = (stressParams[1] - stressParams[0]) / (stressParams[0] - stressParams[2])
delta_sigma = stressParams[0] - stressParams[2] # stress drop, for conversion from radius to magnitude and back
#delta_sigma = 3*1e6 # stress drop, for conversion from radius to magnitude and back

moment2mag  = lambda M: (np.log10(M) - 9.1) / 1.5 # https://gfzpublic.gfz.de/pubman/faces/ViewItemOverviewPage.jsp?itemId=item_4015
rad2moment  = lambda r: 16/7 * delta_sigma * r**3 # Madariaga&Ruiz (2016)

mag2moment  = lambda m: 10**(1.5*m + 9.1)
moment2rad  = lambda M: ( 7/(16 * delta_sigma) * M )**(1/3)

m_c = moment2mag(rad2moment(r_c)) # minimum (completeness) magnitude
a = np.log10(asperityCount)+b*m_c # a-value of prescribed magnitude distribution

GRlaw = lambda m: 10**(-b*(m-m_c)) # Gutenberg-Richter law
pdf = lambda r: 2*b/r_c * (r/r_c)**(-2*b-1) # pdf of GR law expressed in r
ccdf = lambda r: (r/r_c)**(-2*b) # complementary cdf of GR law expressed in r
cdf_inverse = lambda r: r_c * (1-r)**(-1/(2*b)) # inverse cdf of GR law epressed in r. Use this for sampling


r = np.linspace(0.1, 1000, 10000) # some radii for distribution plotting
magnitudes = moment2mag(rad2moment(r)) # magnitudes from these radii

#pdf_vals = pdf(r)
#cdf_vals = 1 - ccdf(r)

# %% Draw samples, make maps

doSave = False
#rand.seed(1) #fix random seed for reproducible maps
mapCount = 20 # how many samples = maps
coverRatioLimit = 1 # target cover ratio. set to 1 for fixed asperity count
bValLimits = [b-0.01*b, b+0.01*b] # b-value interval. set to [0, 1000] to allow all b-values, default 0.25
triggerAsperityCutoff = 25 # upper cutoff for radius of asperities used for triggering, in m
#bValueCondition = lambda: bValLimits[0] <= MLE_artificial_b and MLE_artificial_b <= bValLimits[1]
bValueCondition = True
areaRatios = [] # prepare some lists
ratioReached = []
countsReached = []
bVals = []
aVals = []
asperityCounts = []
crackDensities = []
allArtificialMagnitudes = np.empty([asperityCount, mapCount])

# sample asperity radii from GR distribution
# only use map samples within b-value bounds
triedMaps = 0
goodMaps = 0
#for iMap in range(0, mapCount):
while goodMaps < mapCount:
    triedMaps = triedMaps + 1
    u = np.random.rand(int(asperityCount))      # inverse transform sampling w/ cdf^-1
    r_samples = cdf_inverse(u)
    
    radii = r_samples # get rid of asperities that will be too large for the map. potential cause for bias
    maximumRadius = r_max # radius above which asperities are corrected
    correctedAsperities = len(radii[radii>maximumRadius])
    if correctedAsperities != 0:
        print(f"Map {triedMaps}: Correcting {correctedAsperities} large asperities." )
        radii[radii>maximumRadius] = maximumRadius # artificially get rid of too large asperities. Fix this by introducing a rmax?

    artificial_moments = rad2moment(radii) # Get moments and magnitudes from radius sample
    artificial_magnitudes = moment2mag(artificial_moments)
    artificial_magnitudes_sorted = np.sort(artificial_magnitudes)[::-1] # sort magnitudes, for plotting
    logOfCounts = np.log10(np.arange(1, len(artificial_magnitudes_sorted)+1))
    #artificial_b, artificial_a = np.polyfit(artificial_magnitudes_sorted, logOfCounts, 1)
    
    MLE_estimation = MLE_b_value(artificial_magnitudes, m_c)
    MLE_artificial_b = MLE_estimation[0]
    MLE_artificial_a = MLE_estimation[1]
        
    ixmax = 256
    DcVals = 2/45 *radii/4 # calculate values for asperities, linear dependance
    Rinis = np.sort(0.8*radii/4)[::-1] # save nucleation radii with linear dependance on asperity rad.
    RinisAlt = np.zeros(len(radii)) + 0.8*r_c/4 # calculate constant rini based on completeness magnitude
    
    if bValueCondition:
        goodMaps = goodMaps+1
        print(f"Making map {goodMaps} now")
        
        bVals.append(MLE_artificial_b) # only append b-value to list if map is good
        aVals.append(MLE_artificial_a)
        
        allArtificialMagnitudes[:, goodMaps-1] = artificial_magnitudes
        DcMap, X0, Y0, ratioReachedFlag, aspCount, areaRatio, crackDensity = DcMapGenerator(ixmax, DcVals, radii/4, coverRatioLimit, homogenization = False) # build asperity map
            
        ratioReached.append(ratioReachedFlag)
        countsReached.append(aspCount+1)
        DcMap = np.transpose(DcMap)
        
        stressField = stressFieldGenerator(ixmax, X0, Y0, np.sort(radii)[::-1]/4, stressParams)
        stressField = np.transpose(stressField)
           
        crackDensities.append(crackDensity)
        areaRatios.append(areaRatio)       
        asperityCounts.append(asperityCount)
        
        histoBins = np.linspace(1, 3.5, 10)
        histo_mags = np.linspace(np.min(artificial_magnitudes), np.max(artificial_magnitudes), 100)
        histoLabels = ["magnitude", "N"]
        histoTitle = 'Magnitude Histogram'
        
        if doSave is True:
            fileIndex = str(goodMaps)
            if not os.path.isdir(savePath + fileIndex):
                os.mkdir(savePath + fileIndex)
            
            DcMap.tofile(savePath + fileIndex + "/hetero.bin")
            stressField.tofile(savePath + fileIndex + "/stressField.bin")
            np.savetxt(savePath + fileIndex + "/magnitudes.txt", artificial_magnitudes_sorted, delimiter=',')
            
            saveAsperities(X0, Y0, np.sort(radii)[::-1], Rinis, RinisAlt, savePath, r_cutoff = 25)
            
            ax0 = plotHistoCum(artificial_magnitudes, histoBins, figLabels = histoLabels, figTitle = 'Test: Magnitude exceedance curve \n from radii', bVal = np.round(MLE_artificial_b, 3))
            ax0.plot(histo_mags, GRlaw(histo_mags))
            fig0 = ax0.get_figure()
            fig0.savefig(savePath + fileIndex + "/GRlaw.png")
            plt.close(fig0)
            
            plotSingleContour(DcMap, clims=[0.25, 5.5], cbarLabel="Dc [mm]", title=f"Asperity count = {aspCount+1}, Area ratio = {round(areaRatio,3)}", globalTitle="Dc Map")
            fig1 = plt.gcf()
            fig1.savefig(savePath + fileIndex + "/DCmap.png")
            plt.close(fig1)
            
            plotSingleContour(stressField, cbarLabel="Stress [MPa]", title=f"Initial stress = {stressParams[0]:.2e} MPa, S-value = {round(S_value,4)} ", globalTitle="Initial Stress")
            fig101 = plt.gcf()
            fig101.savefig(savePath + fileIndex + "/stressField.png")
            plt.close(fig101)


artificialbMean = np.mean(bVals) # calculate means of a, b, coverage over all samples
artificialbVar = np.var(bVals)
artificialaMean = np.mean(aVals)
artificialaVar = np.var(aVals)
coverageMean = np.mean(areaRatios)
coverageVar  = np.var(areaRatios)
crackDensityMean = np.mean(crackDensities)

totalb = MLE_b_value(np.ndarray.flatten(allArtificialMagnitudes), m_c)
print(f"MLE b estimate over all asperities: {np.round(totalb[0], 3)}")

np.savetxt(savePath + "areaRatios.txt", np.round(areaRatios, 4), fmt='%1.4f')
np.savetxt(savePath + "bValues.txt", np.round(bVals, 4), fmt='%1.4f')
np.savetxt(savePath + "asperityCounts.txt", np.round(asperityCounts, 4), fmt='%1.4f')

print(f"Coverage ratio average: {np.round(coverageMean, 3)}")
print(f"Coverage ratio variance: {np.round(coverageVar, 3)}")

print(f"Crack density mean: {np.round(crackDensityMean, 3)}")

# %% Plots
plt.ion()

#fig1, ax1 = plt.subplots()
#ax1.plot(r, pdf_vals)
#ax1.set_title("PDF")

#fig2, ax2 = plt.subplots()
#ax2.plot(r, cdf_vals)
#ax2.set_title("CDF")

fig3, ax3 = plt.subplots()
ax3.scatter(np.arange(int(asperityCount)), radii/4)
ax3.set_title("Radii after correction")
ax3.set_xlabel("index")
ax3.set_ylabel("radii [el.]")

fig4, ax4 = plt.subplots()
ax4.scatter(np.arange(int(asperityCount)), artificial_magnitudes)
ax4.set_title("Artificial Magnitudes")
ax4.set_xlabel("index")
ax4.set_ylabel("magnitude")

fig5, ax5 = plt.subplots()
ax5.scatter(artificial_magnitudes_sorted, logOfCounts)
ax5.plot(magnitudes, a-magnitudes*b)
ax5.plot(magnitudes, MLE_artificial_a - magnitudes * MLE_artificial_b)
plt.xlim([0,4])
plt.ylim([-1, 3])
plt.legend(["Sampled magnitudes", "Prescribed distribution", "Fit from sample"])
ax5.set_title("Fit test for last generated Dc map")
ax5.set_xlabel("magnitude")
ax5.set_ylabel("log(count)")

fig6, ax6 = plt.subplots()
ax6.plot(magnitudes, a-magnitudes*b)
ax6.plot(magnitudes, artificialaMean - magnitudes*artificialbMean)
plt.xlim([0,4])
plt.ylim([-1, 3])
plt.legend(["Prescribed distribution", "Averaged fit from all samples"])
ax6.set_title("Fit test for all averaged samples")
ax6.set_xlabel("magnitude")
ax6.set_ylabel("log(count)")

ax0 = plotHistoCum(artificial_magnitudes, histoBins, figLabels = histoLabels, figTitle = 'Test: Magnitude exceedance curve \n from radii', bVal = np.round(MLE_artificial_b, 3))
ax0.plot(histo_mags, GRlaw(histo_mags))
plt.show()

fig10  = plotSingleContour(DcMap, clims=[0.25, 5.5], cbarLabel="Dc [mm]", title=f"Asperity count = {aspCount+1}, Area ratio = {round(areaRatio,3)}", globalTitle="Dc Map")
fig101 = plotSingleContour(stressField, cbarLabel="Stress [MPa]", title=f"Initial stress = {stressParams[0]:.2e} MPa, S-value = {round(S_value,4)} ", globalTitle="Stress Field")

# fig13, ax13 = plt.subplots()
# ax13.scatter(areaRatios, countsReached)
# #ax13.set_xscale("log")
# #ax13.set_yscale("log")
# ax13.set_xlabel("area cover")
# ax13.set_ylabel("asperity counts")

# fig11, ax11 = plt.subplots()
# ax11.scatter(areaRatios, bVals)
# #ax11.set_xscale("log")
# #ax11.set_yscale("log")
# ax11.set_xlabel("area coverage")
# ax11.set_ylabel("b-value")

# fig12, ax12 = plt.subplots()
# ax12.scatter(countsReached, bVals)
# #ax12.set_xscale("log")
# #ax12.set_yscale("log")
# ax12.set_xlabel("asperity counts")
# ax12.set_ylabel("b-value")