import os

import certifi
from scipy.fft import fft, fftfreq
from scipy import signal
import streamlit as st
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import zipfile, io
from itertools import islice
import pandas as pd
from RS_function import RS_function, durt_function
import math
from mpl_toolkits.mplot3d.art3d import Line3DCollection
import time
import pydeck as pdk
import urllib.request as ur
import ssl
import json as js


@st.cache_resource
def myurlopen(url): 
    ctx = ssl.create_default_context(cafile=certifi.where())
    try:
        response = ur.urlopen(url)
    except ur.URLError as e:
        if hasattr(e, 'reason'):
            st.write('We failed to reach a server.')
            st.write('Reason: ', e.reason)
            return()
        elif hasattr(e, 'code'):
            st.write('The server couldn\'t fulfill the request.')
            st.write('Error code: ', e.code)
            return() 
    
    return(response.read())

@st.cache_data
def readFileV2c(_f, f_name):
    for line in islice(f, 1, 2):   
        recTime = line[10:].strip()
        # print(recTime)
    for line in islice(f, 0, 1):
        hypocenter = line[11:].strip()
        # print(hypocenter)
    for line in islice(f, 5, 6):
        nameCh=f_name[:f_name.lower().find(".v2c")-7] + " " +line[13:37].strip()
    # print(nameCh)
    for line in islice(f, 15, 16):
        headerPoints = int(line[:5].strip())
        headerLines = int(line[line.find("lines")-4:line.find("lines")].strip())
    # print(headerPoints); print(headerLines)
    header = readchunk15(f,headerLines)
    # print(header)
    latitude = header[0]
    longitude = header[1]
    # print(latitude, longitude)
    dt = header[33]
    # print(dt)
    for line in islice(f, 0, 1):
        commentLines = int(line[:5].strip())
    for line in islice(f, commentLines, commentLines+1):
        numofPoints =int(line[:9].strip())
    # print(numofPoints)
    accel = readchunk15(f,numofPoints)
    # print(accel)
    f.close()

    return recTime,hypocenter,latitude,longitude,nameCh,dt,numofPoints,accel

@st.cache_data
def readFilepeer(_f, f_name):
    for line in islice(f, 1, 2):   
        recTime = line[:].strip()
        # print(recTime)
    hypocenter = ""
    nameCh=f_name[:f_name.rfind(".")] 
    # print(nameCh)
    latitude = ""
    longitude = ""

    for line in islice(f, 1, 2):
        numofPoints =int(line[line.find("NPTS=")+6:line.find(", DT")].strip())
        # print(numofPoints)
        dt= float(line[line.find(", DT")+5:line.find("SEC")].strip())

    accel = readchunk15(f,int(numofPoints/5))
    # print(accel)
    f.close()

    return recTime,hypocenter,latitude,longitude,nameCh,dt,numofPoints,accel

def chunkstring15(string, length):
    return (float(string[0+i:length+i]) for i in range(0, len(string), length))

def readchunk15(f, numofLines):
    x=[]
    for line in islice(f, 0,  numofLines):
        x = x + list(chunkstring15(line[0:len(line)-1], 15))
    #print(x)
    return x

def chunkstring10(string, length):
    return (float(string[0+i:length+i]) for i in range(0, len(string), length))

def readchunk(f, numofLines):
    x=[]
    for line in islice(f, 0,  numofLines):
        x = x + list(chunkstring10(line[0:len(line)-1], 10))
    #print(x)
    return x
def scaleValue(units):
    if units.lower() =="cm/sec2" or units.lower() == "cm/sec^2" or units.lower() == "cm/s^2" or units.lower() == "cm/sec/sec":
        return 1/980.665
    else:
        return 1.0
def lines(points):
    if points % 8 == 0:
        nLines = int(points/8) 
    else:
        nLines = int(points/8)+1
    return nLines

def startlimAccel(z):
    a1 = next(i for i, x in enumerate(accel1) if abs(x) >z)
    startTime  = max(a1*dtAccel1- 2, 0)
    if EOF==0:
        a2 = next(i for i, x in enumerate(accel2) if abs(x) >z)
        a3 = next(i for i, x in enumerate(accel3) if abs(x) >z)
        startTime  = max(min(a1*dtAccel1,a2*dtAccel2,a3*dtAccel3) - 2, 0)
    return round(startTime,2)

def endlimAccel(z):
    a1 = next(i for i, x in reversed(list(enumerate(accel1))) if abs(x) >z)
    endTime  = max(a1*dtAccel1+ 2, 0)
    if EOF==0:
        a2 = next(i for i, x in reversed(list(enumerate(accel2))) if abs(x) >z)
        a3 = next(i for i, x in reversed(list(enumerate(accel3))) if abs(x) >z)
        endTime  = max(min(a1*dtAccel1,a2*dtAccel2,a3*dtAccel3) +2, 0)
    return round(endTime,2)

def maxaccel(x, t):
    ymax = max(x)
    xpos = x.index(ymax); xmax = t[xpos]
    return [xmax, ymax]

def minaccel(x, t):
    ymin = min(x)
    xpos = x.index(ymin); xmin = t[xpos]
    return [xmin, ymin]

def saveFile():
    textstring=""
    j=0
    textstring += "Time(sec)"
    if wch1:
        textstring += ", " + nameCh1.replace(",","_").replace(" ", "_")
    if wch2:
        textstring += ", " + nameCh2.replace(",","_").replace(" ", "_")
    if wch3:
        textstring += ", " + nameCh3.replace(",","_").replace(" ", "_")
    textstring += "\n"
    index = len(T1)
    while j < index:
        textstring += str(round(T1[j],3))
        if wch1:
            textstring += ", " + str(scaledAccel1[j]) 
        if wch2:
            textstring += ", " + str(scaledAccel2[j])
        if wch3:
            textstring += ", " + str(scaledAccel3[j])
        textstring += "\n"
        j+= 1
    return (textstring)

def rsaveFile():
    textstring=""
    j=0
    textstring += "Time_Period(sec)"
    i = 0
    while i < len(xi):
        if rch1:
            textstring += ", " + nameCh1.replace(",","_").replace(" ", "_") + "_" + str(round(xi[i],3))
        if rch2:
            textstring += ", " + nameCh2.replace(",","_").replace(" ", "_") + "_" + str(round(xi[i],3))
        if rch3:
            textstring += ", " + nameCh3.replace(",","_").replace(" ", "_") + "_" + str(round(xi[i],3))
        i+=1
    textstring += "\n"
    index = len(tT)
    while j < index:
        textstring += str(round(tT[j],3))
        i = 0
        while i < len(xi):
            if rch1:
                textstring += ", " + str(sAll[0][i][j]) 
            if rch2:
                textstring += ", " + str(sAll[1][i][j])
            if rch3:
                textstring += ", " + str(sAll[2][i][j])
            i+=1
        textstring += "\n"
        j+= 1
    return (textstring)

def accelim(x,y,z):
    xmax = max([abs(i) for i in x])
    ymax = max([abs(i) for i in y])
    zmax = max([abs(i) for i in z])
    return max([xmax,ymax,zmax])

def tripartitegrids(scale,plt,ax,xl,xr):
    aSeries = np.array([0.001,0.002,0.003,0.004,0.005,0.006,0.007,0.008,0.009,0.01,0.02,0.03,0.04,0.05,0.06,0.07,0.08,0.09,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,2,3,4,5,6,7,8,9,10,20,30,40,50,60,70,80,90,100])
    dSeries = np.array([0.01,0.02,0.03,0.04,0.05,0.06,0.07,0.08,0.09,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,2,3,4,5,6,7,8,9,10,20,30,40,50,60,70,80,90,100,100,200,300,400,500,600,700,800,900,1000])
    bset= np.array([0.001,0.01,0.1,1,10,100,1000])
    bset2 = np.array([0.006,0.008,0.009,0.06,0.08,0.09,0.6,0.8,0.9,6,7,8,9,60,80,90,600,800,900])
    periodLimit, velLimit =  ax.transData.inverted().transform(ax.transAxes.transform((0.95,0.95)))
    periodLimit0, velLimit0 =  ax.transData.inverted().transform(ax.transAxes.transform((0.0,0.0)))
   

    for i, items in enumerate(aSeries):
        t0 =2*np.pi*velLimit0/(aSeries[i]*scale)
        t1= 2*np.pi*velLimit/(aSeries[i]*scale)
        
        t=t1;v=velLimit
        m = str(aSeries[i])+ "g"
        if aSeries[i] in bset:
            ax.plot([t0,t],[velLimit0,velLimit], linestyle="--", color= 'k',linewidth=0.3)
            if t < 0.95*xr and t > 1.05*xl:
                ax.annotate(m, xy=(t,v), xytext=(t,v), fontsize=5, color= 'k')
        elif aSeries[i] in bset2:
            ax.plot([t0,t1],[velLimit0,velLimit], linestyle="--", color= 'c',linewidth=0.3)
        else:
            ax.plot([t0,t1],[velLimit0,velLimit], linestyle="--", color= 'c',linewidth=0.3)
            if t < 0.95*xr and t > 1.05*xl:
                ax.annotate(m, xy=(t,v), xytext=(t,v), fontsize=5, color= 'c')

    for i, items in enumerate(dSeries):
        t0 =2*np.pi*dSeries[i]/velLimit0
        t1= 2*np.pi*dSeries[i]/velLimit
        t=t0; v=velLimit0
        m= str(dSeries[i])+"cm"
        if dSeries[i] in bset:        
            ax.plot([t0,t1],[velLimit0,velLimit], linestyle="--", color= 'k',linewidth=0.3)
            if t < 0.95*xr and t > 1.05*xl:
                ax.annotate(m, xy=(t,v), xytext=(t,v), ha='left', va="top",fontsize=5, color= 'k')
        elif dSeries[i] in bset2:
            ax.plot([t0,t1],[velLimit0,velLimit], linestyle="--", color= 'm',linewidth=0.3)
        else:
            ax.plot([t0,t1],[velLimit0,velLimit], linestyle="--", color= 'm',linewidth=0.3)
            if t < 0.95*xr and t > 1.05*xl:
                ax.annotate(m, xy=(t,v), xytext=(t,v), ha='left', va="top",fontsize=5, color= 'm')
    return(1)

def resSpectrafn(accel,ax,rU,rT,channel,loglog=False):
    Sfin=[]
    for i in range(0,len(xi)):
        Sfin= RS_function(accel[int(starttime/dtAccel1):int(endtime/dtAccel1)], df, tT, xi[i], Resp_type = rT)
        if option =="Accel":
            sAll[channel,i,:]=Sfin[0,:]*scaleValue(unitsAccel1)
        else:
            sAll[channel,i,:]=Sfin[0,:]
        amax=[tT[np.argmax(abs(sAll[channel,i,:]))], max(abs(sAll[channel,i,:]))]
        labl = "Damping = "+ str(round(xi[i],3))+ ": Max at "+ str(round(amax[0],3)) +"sec, "+str(round(amax[1],2)) + rU
        if loglog:
            ax.loglog(tT,sAll[channel,i,:],label=labl,linewidth=1.0)
        else:
            ax.plot(tT,sAll[channel,i,:],label=labl,linewidth=1.0)
        
    ax.grid()
    ax.set_ylabel(rL)
    return(1)

def resPSASAfns(accel,ax,rU,rT,channel,loglog=False):
    Sfin=[]
    for i in range(0,len(xi)):
        Sfin= RS_function(accel[int(starttime/dtAccel1):int(endtime/dtAccel1)], df, tT, xi[i], Resp_type = 'PSASA')

        PSA=Sfin[0,:]*scaleValue(unitsAccel1)
        SpecA=Sfin[1,:]*scaleValue(unitsAccel1)
        ratio = np.abs(SpecA)/np.abs(PSA)

        if loglog:
            ax.loglog(tT,ratio,label="Damping = "+ str(round(xi[i],3)),linewidth=1.0)
        else:
            ax.plot(tT,ratio,label="Damping = "+ str(round(xi[i],3)),linewidth=1.0)
        
    ax.grid()
    ax.set_ylabel(rL)
    return(1)


def resTripSpectrafn(accel,ax):
    Sfin=[]
    for i in range(0,len(xi)):       
        Sfin= RS_function(accel[int(starttime/dtAccel1):int(endtime/dtAccel1)], df, tT, xi[i], Resp_type = 'SA')
        S=Sfin[0,:]/(2*np.pi/tT)
        labl = 'Damping=' + str(round(xi[i],3))
        ax.plot(tT,S,linewidth=1.0, label = labl)
        

    x_left = np.min(tT); x_right =max(tT)
    ax.set_ylabel('Psuedo Velocity '+ unitsVel1)
    ax.grid()
    ax.set_xscale("log")
    ax.set_yscale("log")
    # x,y =ax.get_ylim()
    # y = y*1.2
    # ax.set_ylim(x,y)
    tripartitegrids(1/scaleValue(unitsAccel1),plt,ax,x_left,x_right)
    ax.set_xlim(x_left,x_right)
    return(1)

def orbitplotfn():

    sLoc = int(starttime/dtAccel1); eLoc = int(endtime/dtAccel1)
    ax.plot(orx[sLoc:eLoc], ory[sLoc:eLoc])
    rotmaxLoc = np.argmax(np.sqrt(np.square(orx[:])+np.square(ory[:])))
    resmax = np.sqrt(np.square(orx[rotmaxLoc])+np.square(ory[rotmaxLoc]))
    resAngle = np.arctan2(orx[rotmaxLoc],ory[rotmaxLoc])
    # st.write(rotmaxLoc,resmax,resAngle)

    ax.plot([0,orx[rotmaxLoc]], [0, ory[rotmaxLoc]], color='red',linewidth=2.0 )
    ax.annotate(str(round(resmax,3)) + "@ " +str(round(resAngle*180/math.pi,2))+ r"$^\circ$", xy=(orx[rotmaxLoc], ory[rotmaxLoc]), xytext=(orx[rotmaxLoc], ory[rotmaxLoc]), fontsize=10, color= 'Blue')
    ax.set_xlabel(xRec + ' ' + rT); ax.set_ylabel(yRec + ' ' + rT)
    maxLimit = max(np.max(orx[sLoc:eLoc]), np.max(ory[sLoc:eLoc]),np.abs(np.min(orx[sLoc:eLoc])),np.abs(np.min(ory[sLoc:eLoc])))/0.95
    ax.set_xlim(-maxLimit, maxLimit)
    ax.set_ylim(-maxLimit, maxLimit)
    x_left, x_right = ax.get_xlim()
    y_low, y_high = ax.get_ylim()
    ax.set_aspect(abs((x_right-x_left)/(y_low-y_high)))
    xlabel=ax.get_xticks()
    zind = np.where(xlabel == 0)[0][0]
    for i in range(zind,len(xlabel)):
        cr = plt.Circle((0, 0), xlabel[i], linestyle="--", color= 'k',linewidth=0.3, fill=False)
        ax.add_patch(cr)

    rotmaxlimit2 = np.zeros((361,2))
    
    for i in range(0,180,1):
        resAngle2 = i/180.0 * np.pi
        resAccel2 = np.zeros(len(orx[:]))
        resAccel2 = (np.array(orx)*np.cos(resAngle2) + np.array(ory)*np.sin(resAngle2))
        rotmaxlimit2[i,:] = absmaxND(resAccel2)*np.cos(resAngle2), absmaxND(resAccel2)*np.sin(resAngle2)
        rotmaxlimit2[i+180,:] = -absmaxND(resAccel2)*np.cos(resAngle2), -absmaxND(resAccel2)*np.sin(resAngle2)
    
    rotmaxlimit2[360,:] = rotmaxlimit2[0,:]
    ax.plot(rotmaxlimit2[:,0], rotmaxlimit2[:,1], color='orange', linestyle="--", linewidth=1.5, label = "Max Accel at each angle")
    ax.grid()
    
    
    return(1)

def adrs(accel,ax):
    tT = np.logspace(-2,1,num=numpts) # Time vector for the spectral response
    Sfin= RS_function(accel[int(float(starttime/dtAccel1)):int(float(endtime)/dtAccel1)], df, tT, dampoption, Resp_type = 'PSASD')
    S = Sfin[0,:]*scaleValue(unitsAccel1)
    area= round(np.trapezoid(Sfin[0,:],Sfin[1,:])/10000,2)
    ax.set_xlabel('Peak D (cm)')

    ax.plot(Sfin[1,:],S,color= 'Red', linewidth=1.0)
    SfinClosed = np.append(np.insert(Sfin[1,:],0,0.0),0.0)
    SClosed = np.append(np.insert(S,0,0.0),0.0)
    ax.fill(SfinClosed,SClosed, "r", alpha=0.5)
    x_left, x_right = ax.get_xlim()
    y_low, y_high = ax.get_ylim()
    ax.set_aspect(abs((x_right-x_left)/(y_low-y_high)))
    radialPeriods(1/scaleValue(unitsAccel1), ax)
    ax.text(x_right/3, y_high/3, str(area) + r"$(m/s)^2$", horizontalalignment='center', fontsize=10, color ='Blue')
    ax.text(0.97, 0.97, 'Damping=' + str(round(dampoption,3)), horizontalalignment='right', verticalalignment='top', fontsize=6, color ='Black',transform=ax.transAxes)
    return(1)

def radialPeriods(scale, ax):
    periodSeries = np.concatenate(( np.arange(0.1,1.0,0.1) , np.arange(1.0,2.0,0.5), np.arange(2.0,endPeriod+1,1) ))
    #print(periodSeries)

    dispLimit, AccelLimit = ax.transData.inverted().transform(ax.transAxes.transform((0.95,0.95)))

    w = 2*np.pi/periodSeries
    w2 = np.square(w)
    a1 = dispLimit*w2/scale
    d1 = a1*scale/w2
    d2 = AccelLimit*scale/w2
    a2 = d2*w2/scale

    for i, items in enumerate(d1):
        if a1[i] < AccelLimit:
            ax.plot([0, d1[i]],[0, a1[i]], linestyle="--", color= 'Blue',linewidth=0.4)
            ax.annotate(round(periodSeries[i],1), xy=(d1[i], a1[i]), xytext=(d1[i], a1[i]), fontsize=5, color= 'Blue')
        else:
            ax.plot([0, d2[i]],[0, a2[i]], linestyle="--", color= 'Blue',linewidth=0.4)
            ax.annotate(round(periodSeries[i],1), xy=(d2[i], a2[i]), xytext=(d2[i], a2[i]), fontsize=5, color = 'Blue')

    return(1)
def absmaxND(a):
    amax = np.max(a)
    amin = np.min(a)
    return np.where(-amin > amax, -amin, amax)

def argmedian(x):
  return np.argpartition(x, len(x) // 2)[len(x) // 2]

def on_clickRotD50(ax, xi):
    #%% Parameters of the response spectra
    if asce7:
        try:
            url = 'https://earthquake.usgs.gov/ws/building-codes/asce7-22/calculate?latitude='+ str(latitude) + '&longitude=' + str(longitude) +'&riskCategory='+ riskc +'&siteClass=' + sitecl + '&title=Example'
            response = myurlopen(url)
        except Exception as e:
            st.write(":red[Error: Error in obtaining ASCE 7-22 spectra. Turn off ASCE 7-22 spectra or check the input parameters for ASCE 7-22 spectra.]")
            st.stop()
        
        if not response:
            st.write(":red[Error: Error in obtaining ASCE 7-22 spectra. Turn off ASCE 7-22 spectra or check the input parameters for ASCE 7-22 spectra.]")
            st.stop()   
        
        rdata = js.loads(response)
        if rdata["request"]["status"] != "success":
            st.write(":red[Error: Error in obtaining ASCE 7-22 spectra. Turn off ASCE 7-22 spectra or check the input parameters for ASCE 7-22 spectra.]")
            st.stop()
        t = rdata["response"]["data"]["multiPeriodDesignSpectrum"]["periods"]
        s = rdata["response"]["data"]["multiPeriodDesignSpectrum"]["ordinates"]
        tmce = rdata["response"]["data"]["multiPeriodMCErSpectrum"]["periods"]
        smce = rdata["response"]["data"]["multiPeriodMCErSpectrum"]["ordinates"]
        
    horRec=np.zeros((2,len(scaledAccel1)))
    placeholder2 = st.empty()

    if  any(x in nameCh1.lower() for x in ["up", "hnz", "-v", "ud"]) :
        if any(x in nameCh2.lower() for x in ["360", "180", "-hnn", "00","-n", "ns", "359", "340"]):
            horRec[0,:] = scaledAccel3.copy()
            horRec[1,:] = scaledAccel2.copy()
            horRec1=nameCh3;horRec2=nameCh2
        else:
            horRec[0,:] = scaledAccel2.copy()
            horRec[1,:] = scaledAccel3.copy()
            horRec1=nameCh2;horRec2=nameCh3

    elif any(x in nameCh2.lower() for x in ["up", "hnz", "-v", "ud"]):
        if any(x in nameCh1.lower() for x in ["360", "180", "-hnn", "00","-n", "ns", "359", "340"]):
            horRec[0,:] = scaledAccel3.copy()
            horRec[1,:] = scaledAccel1.copy()
            horRec1=nameCh3;horRec2=nameCh1
        else:
            horRec[0,:] = scaledAccel1.copy()
            horRec[1,:] = scaledAccel3.copy()
            horRec1=nameCh1;horRec2=nameCh3

    elif any(x in nameCh3.lower() for x in ["up", "hnz", "-v", "ud"]):
        if any(x in nameCh1.lower() for x in ["360", "180", "-hnn", "00","-n", "ns", "359", "340"]):
            horRec[0,:] = scaledAccel2.copy()
            horRec[1,:] = scaledAccel1.copy()
            horRec1=nameCh2;horRec2=nameCh1
        else:
            horRec[0,:] = scaledAccel1.copy()
            horRec[1,:] = scaledAccel2.copy()
            horRec1=nameCh1;horRec2=nameCh2
    
    if "360" in horRec2 or "HNN" in horRec2 or "359" in horRec2:
        horRec2 = horRec2.replace("360 Deg", "NS")
    elif "180" in horRec2:
        horRec[1,:]=[x*-1 for x in horRec[1,:]]
        horRec2 = horRec2.replace("180 Deg", "NS")
    
    if "90" in horRec1 or "HNE" in horRec1:
        horRec1 = horRec1.replace("90 Deg", "EW")
    elif "270" in horRec1 or "250" in horRec1:
        horRec[0,:]=[x*-1 for x in horRec[0,:]]
        horRec1 = horRec1.replace("270 Deg", "EW")


    rotate2 = st.checkbox("Flip Axis", key='rotate2', help="360/NS Channel should be y channel and 90/EW Channel should be x channel. If checked, the x and y channels will be swapped.")
    if rotate2:
        horRec = np.flip(horRec, axis=0)
        horRec1, horRec2 = horRec2, horRec1
    
    st.write("Selected Horizontal Recordings: x = " + horRec1 + " and y = " + horRec2)
    
    tT = np.logspace(-2,1,num=100) # Time vector for the spectral response
    # tT = np.concatenate( (np.arange(0.05, 0.1, 0.01) , np.arange (0.1, 0.5, 0.05) , np.arange (0.5, 2.0, 0.05) , np.arange (2.0, 2.5, 0.05) ,np.arange (2.5, 5.0, 0.05) ,np.arange (5.0, endPeriod, 0.05) ) ) # Time vector for the spectral response
    tT = np.append(tT,[0.1, 0.5, 2.0, 2.5, 5.0]) # Append the periods to the time vector
    tT = np.unique(tT) # Remove duplicates
    tT = np.sort(tT) # Sort the time vector
    df = 1.0/dtAccel1
    Sfin=[]
    L01 = np.where(tT == 0.1)[0][0]
    L05 = np.where(tT == 0.5)[0][0]
    L20 = np.where(tT == 2.0)[0][0] 
    L25 = np.where(tT == 2.5)[0][0] 
    L50 = np.where(tT == 5.0)[0][0] 
    rotmax = np.zeros((180,3,len(tT)))
    ASI = np.zeros((360)); SI = np.zeros((360)); DSI = np.zeros((360))
    Azimuth = np.zeros((360))
    # rotmaxlimit = np.zeros((360,2))
    
    for i in range(0,180,1):
        if (i % 10) == 0:
            placeholder2.write("Getting spectra for angle " + str(i))
        resAngle = i/180.0 * np.pi
        resAccel = np.zeros((len(horRec[0,:])))
        resAccel = (horRec[0,:]*np.cos(resAngle)+horRec[1,:]*np.sin(resAngle))
        # rotmaxlimit[i,:] = absmaxND(resAccel)*np.cos(resAngle), absmaxND(resAccel)*np.sin(resAngle)
        # rotmaxlimit[i+180,:] = -absmaxND(resAccel)*np.cos(resAngle), -absmaxND(resAccel)*np.sin(resAngle)
        Sfin= RS_function(resAccel[int(float(starttime/dtAccel1)):int(float(endtime)/dtAccel1)], df, tT, xi, Resp_type = 'PSAPSVSD')
        rotmax[i,:,:]= Sfin[:,:]
        ASI[i] = np.trapezoid(Sfin[0,:][L01:L05+1],tT[L01:L05+1])
        ASI[i+180] = ASI[i]
        SI[i] = np.trapezoid(Sfin[1,:][L01:L25+1],tT[L01:L25+1])*980.665
        SI[i+180] = SI[i]
        DSI[i] = np.trapezoid(Sfin[2,:][L20:L50+1],tT[L20:L50+1])*980.665
        DSI[i+180] = DSI[i]
        Az = 450 - i
        if Az >= 360:
            Az = Az - 360
        Azimuth[i] = Az; Azimuth[i+180] = 180 + Az
    

    placeholder2.write("Completed getting spectra for all angles")
    rotD50Spec = np.zeros((3,len(tT)));rotD100Spec = np.zeros((3,len(tT)));rotD00Spec = np.zeros((3,len(tT)))
    
    for j in range(0,3,1):
        for i in range(0,len(tT),1):
            rotD50Spec[j,i] = np.median(rotmax[:,j,i])
            rotD100Spec[j,i] = np.max(rotmax[:,j,i])
            rotD00Spec[j,i] = np.min(rotmax[:,j,i])



    Sfin1= RS_function(horRec[0,:][int(float(starttime/dtAccel1)):int(float(endtime)/dtAccel1)], df, tT, xi, Resp_type = 'PSA')
    Sfin2= RS_function(horRec[1,:][int(float(starttime/dtAccel1)):int(float(endtime)/dtAccel1)], df, tT, xi, Resp_type = 'PSA')
    geomeanSpectra = np.sqrt(np.array(Sfin1[0:])*np.array(Sfin2[0,:]))
    logolog2 = st.checkbox("Log-Log Plot", key='loglog2', help="If checked, the plot will be displayed in log-log scale.")
    ax.set_xlabel('Period (secs)')
    ax.set_ylabel('PSA (g)')
    



    if logolog2:
        ax.loglog(tT,rotD50Spec[0],color= 'Red', linewidth=1.0, label = "RotD50 Response Spectrum")
        ax.loglog(tT,rotD100Spec[0],color= 'Red', linestyle="--", linewidth=1.0, label = "RotD100 Response Spectrum")
        ax.loglog(tT,rotD00Spec[0],color= 'Red', linestyle='-.', linewidth=1.0, label = "RotD00 Response Spectrum")
        ax.loglog(tT,geomeanSpectra[0,:],color= 'k', linewidth=1.0, label = "Geomean Spectra")
        if asce7:
            ax.loglog(t,s,color= 'Blue', linestyle=":", linewidth=1.5, label = "ASCE 7-22 Design Spectrum")
            ax.loglog(tmce,smce,color= 'Green', linestyle=":", linewidth=1.5, label = "ASCE 7-22 MCEr Spectrum")
        plt.legend(loc="lower left",fontsize = 'x-small')
        for i in range(0,180,1):
            ax.loglog(tT,rotmax[i,0,:],color= 'Gray', linestyle=":", linewidth=0.5, alpha=0.3)
    else:
        ax.plot(tT,rotD50Spec[0],color= 'Red', linewidth=1.0, label = "RotD50 Response Spectrum")
        ax.plot(tT,rotD100Spec[0],color= 'Red', linestyle="--", linewidth=1.0, label = "RotD100 Response Spectrum")
        ax.plot(tT,rotD00Spec[0],color= 'Red', linestyle='-.', linewidth=1.0, label = "RotD00 Response Spectrum")
        ax.plot(tT,geomeanSpectra[0,:],color= 'k', linewidth=1.0, label = "Geomean Spectra")
        if asce7:
            ax.plot(t,s,color= 'Blue', linestyle=":", linewidth=1.5, label = "ASCE 7-22 Design Spectrum")
            ax.plot(tmce,smce,color= 'Green', linestyle=":", linewidth=1.5, label = "ASCE 7-22 MCEr Spectrum")
        plt.legend(loc="center right",fontsize = 'x-small')
        for i in range(0,180,1):
            ax.plot(tT,rotmax[i,0,:],color= 'Gray', linestyle=":", linewidth=0.5, alpha=0.3)
    st.write("Gray Dotted Lines: Spectra at each azimuth angle")


    
    ax.text(0.97, 0.97, 'Damping=' + str(round(xi,3)), horizontalalignment='right', verticalalignment='top', fontsize=6, color ='Black',transform=ax.transAxes)
    ax.grid()
    st.pyplot(fig6)

    ASIRotD00 = np.trapezoid(rotD00Spec[0,L01:L05+1],tT[L01:L05+1])
    ASIRotD50 = np.trapezoid(rotD50Spec[0,L01:L05+1],tT[L01:L05+1])
    ASIRotD100 = np.trapezoid(rotD100Spec[0,L01:L05+1],tT[L01:L05+1])

    ASIRotD50A = np.full((360), ASIRotD50)
    ASIRotD00A = np.full((360), ASIRotD00)
    ASIRotD100A = np.full((360), ASIRotD100)

    Azimuthpi = 2 * np.pi * Azimuth / 360
    figASI, ax = plt.subplots(subplot_kw={'projection': 'polar'})
    ax.set_theta_zero_location("N")  # theta=0 at the top
    ax.set_theta_direction(-1)
    ax.plot(Azimuthpi, ASI, label='ASI')
    ax.plot(Azimuthpi, ASIRotD50A, linestyle='--', color='red', label='RotD50 ASI')
    ax.plot(Azimuthpi, ASIRotD00A, linestyle='-.', color='blue', label='RotD00 ASI')
    ax.plot(Azimuthpi, ASIRotD100A, linestyle=':', color='green', label='RotD100 ASI')
    ax.set_xticks(np.arange(0, 2.0 * np.pi, np.pi / 6))
    ax.set_rlabel_position(45)
    ax.grid(True)
    figASI.legend (loc='outside upper right', fontsize='small')
    figASI.suptitle('Acceleration Spectrum Intensity (g.seconds)*', fontsize=10)
    ax.annotate('*Plotted against azimuth angles (NS = 0 or 360/180 Deg, EW = 90/270 Deg)',
        xy = (1.2, -0.2),
        xycoords='axes fraction',
        ha='right',
        va="center",
        fontsize=6)
    st.pyplot(figASI)

    SIRotD00 = np.trapezoid(rotD00Spec[1,L01:L25+1],tT[L01:L25+1])*980.665
    SIRotD50 = np.trapezoid(rotD50Spec[1,L01:L25+1],tT[L01:L25+1])*980.665
    SIRotD100 = np.trapezoid(rotD100Spec[1,L01:L25+1],tT[L01:L25+1])*980.665

    SIRotD50A = np.full((360), SIRotD50)
    SIRotD00A = np.full((360), SIRotD00)
    SIRotD100A = np.full((360), SIRotD100)


    figSI, ax = plt.subplots(subplot_kw={'projection': 'polar'})
    ax.set_theta_zero_location("N")  # theta=0 at the top
    ax.set_theta_direction(-1)
    ax.plot(Azimuthpi, SI, label='SI')
    ax.plot(Azimuthpi, SIRotD50A, linestyle='--', color='red', label='RotD50 SI')
    ax.plot(Azimuthpi, SIRotD00A, linestyle='-.', color='blue', label='RotD00 SI')
    ax.plot(Azimuthpi, SIRotD100A, linestyle=':', color='green', label='RotD100 SI')
    ax.set_xticks(np.arange(0, 2.0 * np.pi, np.pi / 6))
    ax.set_rlabel_position(45)
    ax.grid(True)
    figSI.legend (loc='outside upper right', fontsize='small')
    figSI.suptitle('Velocity Spectrum Intensity (cm)*', fontsize=10)
    ax.annotate('*Plotted against azimuth angles (NS = 0 or 360/180 Deg, EW = 90/270 Deg)',
        xy = (1.2, -0.2),
        xycoords='axes fraction',
        ha='right',
        va="center",
        fontsize=6)
    st.pyplot(figSI)

    DSIRotD00 = np.trapezoid(rotD00Spec[2,L20:L50+1],tT[L20:L50+1])*980.665
    DSIRotD50 = np.trapezoid(rotD50Spec[2,L20:L50+1],tT[L20:L50+1])*980.665
    DSIRotD100 = np.trapezoid(rotD100Spec[2,L20:L50+1],tT[L20:L50+1])*980.665

    DSIRotD50A = np.full((360), DSIRotD50)
    DSIRotD00A = np.full((360), DSIRotD00)
    DSIRotD100A = np.full((360), DSIRotD100)

    figDSI, ax = plt.subplots(subplot_kw={'projection': 'polar'})
    ax.set_theta_zero_location("N")  # theta=0 at the top
    ax.set_theta_direction(-1)
    ax.plot(Azimuthpi, DSI, label='DSI')
    ax.plot(Azimuthpi, DSIRotD50A, linestyle='--', color='red', label='RotD50 DSI')
    ax.plot(Azimuthpi, DSIRotD00A, linestyle='-.', color='blue', label='RotD00 DSI')
    ax.plot(Azimuthpi, DSIRotD100A, linestyle=':', color='green', label='RotD100 DSI')
    ax.set_xticks(np.arange(0, 2.0 * np.pi, np.pi / 6))
    ax.set_rlabel_position(45)
    ax.grid(True)
    figDSI.legend (loc='outside upper right', fontsize='small')
    figDSI.suptitle('Displacement Spectrum Intensity (cm.secs)*', fontsize=10)
    ax.annotate('*Plotted against azimuth angles (NS = 0 or 360/180 Deg, EW = 90/270 Deg)',
        xy = (1.2, -0.2),
        xycoords='axes fraction',
        ha='right',
        va="center",
        fontsize=6)
    st.pyplot(figDSI)
    
    imRatios = {'Name': ['Acceleration Spectra Intensity (ASI)', 'Spectral Instensity (SI)', 'Displacement Spectral Intensity (DSI)'],
        'Min': [np.min(ASI), np.min(SI), np.min(DSI)],
        'Median': [np.median(ASI), np.median(SI), np.median(DSI)],
        'Max': [np.max(ASI), np.max(SI), np.max(DSI)],
        'RotD00 Spec': [ASIRotD00, SIRotD00, DSIRotD00],
        'RotD50 Spec': [ASIRotD50, SIRotD50, DSIRotD50],
        'RotD100 Spec': [ASIRotD100, SIRotD100, DSIRotD100],
        'RotD100/RotD50': [ASIRotD100/ASIRotD50, SIRotD100/SIRotD50, DSIRotD100/DSIRotD50]}
    dfRatios = pd.DataFrame(imRatios)
    dfRatios.set_index('Name', inplace=True)
    st.write(dfRatios.round(2)) 
    st.write("The rotation independent measures RotD00, RotD50, RotD100 for ASI, SI, and DSI are calculated from the RotD00, RotD50, RotD100 Spectra, which in turn is computed by taking the minimum, median and maximum of the spectra respectly at each period for all azimuths. The minimum, median and maximum ASI, SI and DSI for all azimuths is also shown for comparison, in the table above.")
    
    rot50text = "Damping = " + str(round(xi,3)) + "\n"
    rot50text += "Time_Period(sec)"
    rot50text += ", " + "RotD00, Geomean, RotD50, RotD100\n"
    i = 0
    while i < len(tT):
        rot50text += str(round(tT[i],3))
        rot50text += ", " + str(round(rotD00Spec[0,i],3)) + ", " + str(round(geomeanSpectra[0,i],3)) + ", " + str(round(rotD50Spec[0,i],3)) + ", " + str(round(rotD100Spec[0,i],3))
        rot50text += "\n"
        i += 1
    return(rot50text)



def click_button():
    st.session_state.clicked = True

def d3animate():
    global c  
    global arate
    arate = 1

    if  any(x in nameCh1.lower() for x in ["up", "hnz", "-v", "ud"]) :
        if any(x in nameCh2.lower() for x in ["360", "180", "-hnn", "00","-n", "ns","340", "359"]):
            xa = scaledAccel3.copy(); ya = scaledAccel2.copy(); za = scaledAccel1.copy()
            xv = vel3.copy(); yv = vel2.copy(); zv = vel1.copy()
            x = displ3.copy(); y = displ2.copy(); z = displ1.copy()
            xRec=nameCh3;yRec=nameCh2;zRec=nameCh1
        else:
            xa = scaledAccel2.copy(); ya = scaledAccel3.copy(); za = scaledAccel1.copy()
            xv = vel2.copy(); yv = vel3.copy(); zv = vel1.copy()
            x = displ2.copy(); y = displ2.copy(); z = displ1.copy()
            xRec=nameCh2;yRec=nameCh3;zRec=nameCh1
    elif any(x in nameCh2.lower() for x in ["up", "hnz", "-v", "ud"]):
        if any(x in nameCh1.lower() for x in ["360", "180", "-hnn", "00","-n", "ns","340", "359"]):
            xa = scaledAccel3.copy(); ya = scaledAccel1.copy(); za = scaledAccel2.copy()
            xv = vel3.copy(); yv = vel1.copy(); zv = vel2.copy()
            x = displ3.copy(); y = displ1.copy(); z = displ2.copy()
            xRec=nameCh3;yRec=nameCh1;zRec=nameCh2
        else:
            xa = scaledAccel1.copy(); ya = scaledAccel3.copy(); za = scaledAccel2.copy()
            xv = vel1.copy(); yv = vel3.copy(); zv = vel2.copy()
            x = displ1.copy(); y = displ3.copy(); z = displ2.copy()
            xRec=nameCh1;yRec=nameCh3;zRec=nameCh2

    elif any(x in nameCh3.lower() for x in ["up", "hnz", "-v", "ud"]):
        if any(x in nameCh1.lower() for x in ["360", "180", "-hnn", "00","-n", "ns","340", "359"]):
            xa = scaledAccel2.copy(); ya = scaledAccel1.copy(); za = scaledAccel3.copy()
            xv = vel2.copy(); yv = vel1.copy(); zv = vel3.copy()
            x = displ2.copy(); y = displ1.copy(); z = displ3.copy()
            xRec=nameCh2;yRec=nameCh1;zRec=nameCh3
        else:
            xa = scaledAccel1.copy(); ya = scaledAccel2.copy(); za = scaledAccel3.copy()
            xv = vel1.copy(); yv = vel2.copy(); zv = vel3.copy()
            x = displ1.copy(); y = displ2.copy(); z = displ3.copy()
            xRec=nameCh1;yRec=nameCh2;zRec=nameCh3
    
    if "360" in yRec or "359" in yRec or "HNN" in yRec:
        yRec = yRec.replace("360 Deg", "NS")
    elif "180" in yRec or "179" in yRec:
        ya[:]=[i*-1 for i in ya[:]]
        yv[:]=[i*-1 for i in yv[:]]
        y[:]=[i*-1 for i in y[:]]
        yRec = yRec.replace("180 Deg", "NS")
    
    if "90" in xRec:
        xRec = xRec.replace("90 Deg", "EW")
    elif "270" in xRec or "250" in xRec:
        xa[:]=[i*-1 for i in xa[:]]
        xv[:]=[i*-1 for i in xv[:]]
        x[:]=[i*-1 for i in x[:]]
        xRec = xRec.replace("270 Deg", "EW")

    rotate3 = st.checkbox("Flip Horizontal Axis", key='rotate3', help="360/NS Channel should be y channel and 90/EW channel should be x channel. If checked, the x and y channels will be swapped.")
    if rotate3:
        xa, ya = ya, xa
        xv, yv = yv, xv
        x, y = y, x
        xRec, yRec = yRec, xRec

    figAnim, ax = plt.subplot_mosaic([["A"],["B"],["C"],["D"]],
                             per_subplot_kw={('A'): {'projection': '3d'}},
                             gridspec_kw={'height_ratios': [10,1,1,1],
                                          'width_ratios': [1], "wspace": 0.01, "hspace": 0.1, "top": 0.99, "left": 0.01, "right": 0.99, "bottom": 0.01},
                             figsize=(14, 20))

    locanvasdex1=int(starttime/dtDispl1); highIndex1=int(endtime/dtDispl1); 
    
    ax['B'].set_xlim([starttime, endtime])
    ax['C'].set_xlim([starttime, endtime])
    ax['D'].set_xlim([starttime, endtime])
    c1,c2 = st.columns(2)
    with c1:
        anioption = st.selectbox("Select Animation Option", ["Accel", "Vel", "Disp"], key="anioption")
    with c2:
        arate = st.slider("Animation Rate", 1, 10, 5, key="arate")
    yaxislimit = round(accelim(scaledAccel1, scaledAccel2, scaledAccel3)*1.1,2)
    nyaxislimit = 0.0 - yaxislimit
    E1, Az = st.columns(2)
    with E1:
        Elev = st.slider("Elevation", -90, 90, 40, step=10, key="Elev")
    with Az:
        Azim = st.slider("Azimuth", 0, 360, 135, step = 15, key="Azim")
    if Azim <= 270:
        Azim = 90 - Azim 
    else:
        Azim = 450 - Azim

    ax["A"].view_init(elev=Elev, azim=Azim)
    if anioption =="Accel":
        ax['B'].set_ylabel("Accel (g)")
        ax['C'].set_ylabel("Accel (g)")
        ax['D'].set_ylabel("Accel (g)")
    elif anioption =="Vel":
        ax['B'].set_ylabel("Vel (cm/sec)")
        ax['C'].set_ylabel("Vel (cm/sec)")
        ax['D'].set_ylabel("Vel (cm/sec)")
        yaxislimit = round(accelim(xv, yv, zv)*1.1,2)
        nyaxislimit = 0.0 - yaxislimit
    else:
        ax['B'].set_ylabel("Disp (cm)")
        ax['C'].set_ylabel("Disp (cm)")
        ax['D'].set_ylabel("Disp (cm)")
        yaxislimit = round(accelim(x, y, z)*1.1,2)
        nyaxislimit = 0.0 - yaxislimit

    ax['B'].set_ylim([nyaxislimit, yaxislimit])
    ax['C'].set_ylim([nyaxislimit, yaxislimit])
    ax['D'].set_ylim([nyaxislimit, yaxislimit])
    ax['B'].plot([],[], label="Channel2", color= 'Blue', linewidth=1.0)
    ax['C'].plot([],[], label="Channel3", color= 'Green', linewidth=1.0)
    ax['D'].plot([],[], label="Channel1", color= 'Red', linewidth=1.0)
    plt.subplots_adjust(left=0.05, right=0.95, top=0.95, bottom=0.05)

    ax['A'].set_xlabel(xRec + " displacement (cm)", fontsize=7)
    ax['A'].set_ylabel(yRec + " displacement (cm)", fontsize=7)
    ax['A'].set_zlabel(zRec + " displacement (cm)", fontsize=7)
    x_limits = [np.min(x),np.max(x)]
    y_limits = [np.min(y),np.max(y)]
    z_limits = [np.min(z),np.max(z)]

    x_range = abs(x_limits[1] - x_limits[0])
    x_middle = np.mean(x_limits)
    y_range = abs(y_limits[1] - y_limits[0])
    y_middle = np.mean(y_limits)
    z_range = abs(z_limits[1] - z_limits[0])
    z_middle = np.mean(z_limits)
    plot_radius = 0.5*max([x_range, y_range, z_range])

    ax['A'].set_xlim3d([x_middle - plot_radius, x_middle + plot_radius])
    ax['A'].set_ylim3d([y_middle - plot_radius, y_middle + plot_radius])
    ax['A'].set_zlim3d([z_middle - plot_radius, z_middle + plot_radius])

    zmin = np.min(z[locanvasdex1:highIndex1])
    zdispRange = np.max(z[locanvasdex1:highIndex1])-zmin
    points = np.array([x[locanvasdex1:locanvasdex1+2],y[locanvasdex1:locanvasdex1+2],z[locanvasdex1:locanvasdex1+2]]).T.reshape(-1, 1, 3)
    trace = np.concatenate([points[:-1], points[1:]], axis = 1)
    line_collection = Line3DCollection(trace, array = z[locanvasdex1:locanvasdex1+2], cmap ="rainbow")
    c=ax['A'].add_collection(line_collection)
    ax['B'].set_title(xRec)
    ax['C'].set_title(yRec)
    ax['D'].set_title(zRec)
    if anioption =="Accel":
        sx = xa; sy = ya; sz = za
    elif anioption =="Vel":
        sx = xv; sy = yv; sz = zv
    else:
        sx = x; sy = y; sz = z
    allpoints = np.array([x[locanvasdex1:highIndex1],y[locanvasdex1:highIndex1],z[locanvasdex1:highIndex1]]).T.reshape(-1, 1, 3)
    alltrace = trace = np.concatenate([allpoints[:-1], allpoints[1:]], axis = 1)
    the_plot = st.pyplot(figAnim)
    for i in range (0, int((highIndex1-locanvasdex1)/(10*arate))+1):
        
        update_plot(i,ax,sx,sy,sz,alltrace,z[locanvasdex1:highIndex1],zmin,zdispRange,dtDispl1,locanvasdex1)
        the_plot.pyplot(figAnim)
        time.sleep(0.01)
    the_plot.pyplot(figAnim)

    

def update_plot(frame,ax,x,y,z,alltrace,zd,zmin,zdispRange,dt,st):
    for text in ax['A'].texts:
        text.remove()
    ax['A'].text(0.01, 0.01, 0.0, 'Time = ' + str(round((st+frame*10*arate)*dt,1)) + ' secs', horizontalalignment='left', verticalalignment='top', fontsize=14, color ='Red',transform=ax['A'].transAxes)
    # ax['A'].set_title('Time = ' + str(round((st+frame*10*arate)*dt,1)) + ' secs')

    if frame*10*arate +2 <= alltrace.shape[0]:
        for collec in ax['A'].collections:
            collec.remove()
        trace = alltrace[:frame*10*arate+1]
        linecolor = (255*(np.array(zd[:frame*10*arate+1])-zmin)/zdispRange).astype(int)
        line_collection = Line3DCollection(trace, color=plt.cm.jet(linecolor),linewidth=3.0)
        c = ax['A'].add_collection(line_collection)
        ax['A'].scatter(alltrace[frame*10*arate+1][1][0],alltrace[frame*10*arate+1][1][1],alltrace[frame*10*arate+1][1][2],s=30, color = 'Red')

    if frame*10*arate +3 <= alltrace.shape[0]:
        for line in ax['B'].lines:
            line.remove()
        for line in ax['C'].lines:
            line.remove()
        for line in ax['D'].lines:
            line.remove()
        tlim = st+frame*10*arate+2
        ax['B'].plot(T1[:tlim],x[:tlim], color= 'Blue', linewidth=1.0)
        ax['B'].plot([T1[tlim],T1[tlim]],ax['B'].get_ylim(), linestyle="--", color= 'k',linewidth=0.3)
        ax['C'].plot(T1[:tlim],y[:tlim], color= 'Green', linewidth=1.0)
        ax['C'].plot([T1[tlim],T1[tlim]],ax['C'].get_ylim(), linestyle="--", color= 'k',linewidth=0.3)
        ax['D'].plot(T1[:tlim],z[:tlim], color= 'Red', linewidth=1.0)
        ax['D'].plot([T1[tlim],T1[tlim]],ax['D'].get_ylim(), linestyle="--", color= 'k',linewidth=0.3)

    return()

def cav(T, Y, std="std"):
    cav = 0.0
    t0 = math.ceil(T[0]); te = math.floor(T[-1])
    if std != "std":
        cav = np.trapezoid(np.abs(Y[:len(Y)]), T[:len(Y)]) 
    else:
        # print(t0, te)
        for i in range(t0, te, 1):
            starttime = float(i)
            endtime = float(i + 1.0)
            # print(np.where(T==starttime)[0][0], ":", np.where(T>=endtime)[0][0])
            heaviSide = np.max(np.abs(Y[np.where(T>=starttime)[0][0]:np.where(T>=endtime)[0][0]+1])) >= 0.025
            cav += np.trapezoid(np.abs(Y[np.where(T>=starttime)[0][0]:np.where(T>=endtime)[0][0]+1]), T[np.where(T>=starttime)[0][0]:np.where(T>=endtime)[0][0]+1]) if heaviSide else 0.0
        if T[0] < t0:
            starttime = float(T[0])
            endtime = float(t0)
            heaviSide = np.max(np.abs(Y[np.where(T>=starttime)[0][0]:np.where(T>=endtime)[0][0]+1])) >= 0.025
            cav += np.trapezoid(np.abs(Y[np.where(T>=starttime)[0][0]:np.where(T>=endtime)[0][0]+1]), T[np.where(T>=starttime)[0][0]:np.where(T>=endtime)[0][0]+1]) if heaviSide else 0.0
        if T[-1] > te:
            starttime = float(te)
            endtime = float(T[-1])
            heaviSide = np.max(np.abs(Y[np.where(T>=starttime)[0][0]:np.where(T>=endtime)[0][0]+1])) >= 0.025
            cav += np.trapezoid(np.abs(Y[np.where(T>=starttime)[0][0]:np.where(T>=endtime)[0][0]+1]), T[np.where(T>=starttime)[0][0]:np.where(T>=endtime)[0][0]+1]) if heaviSide else 0.0
    return cav

# Title
if 'clicked' not in st.session_state:
    st.session_state.clicked = False

st.title("Vizualize/Plot Recorded Earthquake Ground Motions")
versionstr = "Version 2.12 (revision date 8/16/2026)"
st.badge(versionstr, color="green")
st.write("V2/V2c files are free-field earthquake records that can be downloaded from Center for Earthquake Engineering Strong Motion CESMD webiste.  Download free-field records (multiple ok) and do not unzip.")
st.write("https://www.strongmotioncenter.org/")
st.write("Can also read Peer Ground Motion files from https://ngawest2.berkeley.edu/")
st.write("Can use url parameters to directly link to a zip file on the web, for example: https://appreadv2-8tcju9gckv5rnfcrja59nj.streamlit.app/?cesmd_url= :red[YOUR URL]")
st.write("This app helps read the file, show the recording and create spectra from the recordings.")
st.write(":red[Known issues with the app: Where files are named with non-cardinal angles, app is unable to determine which is the NS or EW channel,]"
":red[in such cases, please rename the files to include cardinal angles in the file name or flip axis at appriate places using the options in the app.]")
st.write("Orbit plots and Tripartite Spectra options are included.")

if "cesmd_url" in st.query_params.keys():
    cesmd_path = st.query_params["cesmd_url"]
    st.write (":red[URL provided in query parameter: " + cesmd_path + "]")
    try:
        cesmd_temp_dl = ur.urlretrieve(cesmd_path)
    except Exception as e:
        st.write(":red[Error: Invalid URL provided in the query parameter. Please check the URL and try again.]")
        st.stop()
    #print(cesmd_temp_dl[0])
    with open(cesmd_temp_dl[0], 'rb') as f:
        filenames = io.BytesIO(f.read())
    exact_file_name = cesmd_path
else:
    filenames = st.file_uploader("Upload zip file (links work if used in \"Browse Files\")", type=["zip"])
    exact_file_name = filenames.name if filenames is not None else None

def reset_app():
    st.query_params.clear()
    st.session_state.clicked = False   

st.button("Reset App", type="primary",on_click=reset_app)
if filenames != None:
    if "download" in exact_file_name:
        exact_file_name = exact_file_name.split("download")[0] + "download.zip"

V2c = V2 = peer = False
f= None
f_all=[];f_name=[]
stationNo = 0

japan = False
if filenames != None:
    if exact_file_name.lower()[-4:]==".zip":
        archive = zipfile.ZipFile(filenames, 'r')
        flist = archive.namelist()
        filenames2=io.BytesIO(archive.read(flist[0]))
        # print (flist)
        if any("kik" in vfl.lower() for vfl in flist) or any("kiknet" in vfl.lower() for vfl in flist):
            japan = True
            

        if len(flist) > 1 and flist[0][-4:].lower() != ".zip" and japan==False:
            for index,vfl in enumerate(flist):
                if vfl[-4:].lower()==".v2c":
                    f_all.append(io.TextIOWrapper(io.BytesIO(archive.read(vfl))))
                    f_name.append(vfl)
                    V2c =True
                if vfl[-3:].lower()==".v2":
                    f=io.TextIOWrapper(io.BytesIO(archive.read(vfl)))
                    V2 =True
                    break
                if vfl[-4:].lower()==".at2" or vfl[-4:].lower()==".dt2" or vfl[-4:].lower()==".vt2":
                    peer= True
                    f_all.append(io.TextIOWrapper(io.BytesIO(archive.read(vfl))))
                    f_name.append(vfl)
            if len(f_all) == 0 and f == None:
                st.write('Error', 'Zip file does not contain freefield .v2 or .V2c file*')
                st.stop()

        elif len(flist) > 1 and flist[0][-4:].lower() == ".zip" and japan==False:
            st.write(":red[Multiple files found in the zip file, please select the file to view]")
            selected_file = st.selectbox("Select file to view", flist, key="file_select")
            filenames2=io.BytesIO(archive.read(selected_file))
            archive2 = zipfile.ZipFile(filenames2, 'r')
            flist2 = archive2.namelist()
            for index,vfl in enumerate(flist2):
                if vfl[-4:].lower()==".v2c":
                    f_all.append(io.TextIOWrapper(io.BytesIO(archive2.read(vfl))))
                    f_name.append(vfl)
                    V2c = True
                if vfl[-3:].lower()==".v2":
                    f=io.TextIOWrapper(io.BytesIO(archive2.read(vfl)))
                    V2 = True
                    break
            if len(f_all) == 0 and f == None:
                st.error('Error', 'Zip file does not contain freefield .v2 or .V2c file')
                st.stop()


        else:
            archive2 = zipfile.ZipFile(filenames2, 'r')
            flist2 = archive2.namelist()
            for index,vfl in enumerate(flist2):
                if vfl[-4:].lower()==".v2c":
                    f_all.append(io.TextIOWrapper(io.BytesIO(archive2.read(vfl))))
                    f_name.append(vfl)
                    V2c = True
                if vfl[-3:].lower()==".v2":
                    f=io.TextIOWrapper(io.BytesIO(archive2.read(vfl)))
                    V2 = True
                    break
            if len(f_all) == 0 and f == None:
                st.error('Error', 'Zip file does not contain freefield .v2 or .V2c file')
                st.stop()
    elif filenames[0][-3:].lower()==".v2":
        f=open(filenames[0])
        V2 = True
    else:
        st.write('Error', 'V2 File not selected, exiting')
        st.stop()

    placeholder = st.empty()
    EOF =0
    if peer:
        placeholder.write("Reading peer file")
        recnames = [ftemp[:len(ftemp)-7] for ftemp in f_name if ftemp[-4:].lower() in [".at2", ".dt2", ".vt2"]]
        recnames = [ii for n,ii in enumerate(recnames) if ii not in recnames[:n]]
        st.write(":red[Multiple files found in the zip file, please select the file to view]")
        selected_file = st.selectbox("Select file to view", recnames, key="file_select_peer")
        f_selected = [ftemp for ftemp in f_name if selected_file in ftemp]
        EOF = 0
        nsfiles = ["NS", "-N", "-S","00", "-T"] + [str(i).zfill(3) for i in range(0,45)] +[str(i).zfill(3) for i in range(316,361)] + \
[str(i).zfill(3) for i in range(136,226)] 
        ewfiles = ["EW", "-E", "-W", "-L"]+ [str(i).zfill(3) for i in range(45,136)]  + \
[str(i).zfill(3) for i in range(226,316)] 
        udfiles = ["UD", "-V", "UP", "DWN", "-Z"] 
        for index,vfl in enumerate(f_name):
            if vfl in f_selected:
                selected_direction = None
                placeholder.write("Reading Peer file " + str(index))
                # print(vfl)
                if not any(x in vfl for x in nsfiles+ewfiles+udfiles) and any(x in vfl for x in ["AT2", "DT2", "VT2"]):
                    st.write("Error:", "Cannot determine direction of components")
                    st.write("You must pick direction to proceed:", vfl)
                    selected_direction = st.selectbox("Select direction", ["NS", "EW", "UD"], key="direction_select_peer"+ str(index))
                    vfl = vfl.replace(".", selected_direction + "." )
                if any(x + ".AT2" in vfl for x in nsfiles):
                    f = f_all[index]
                    recTime,hypocenter,latitude,longitude,nameCh1,dtAccel1,numofPointsAccel1,accel1 = readFilepeer(f,f_name[index])
                    if selected_direction != None:
                        nameCh1 = nameCh1 + "." + selected_direction
                elif any(x + ".AT2" in vfl for x in ewfiles):
                    f = f_all[index]
                    recTime,hypocenter,latitude,longitude,nameCh2,dtAccel2,numofPointsAccel2,accel2 = readFilepeer(f,f_name[index])
                    if selected_direction != None:
                        nameCh2 = nameCh2 + "." + selected_direction
                elif any(x + ".AT2" in vfl for x in udfiles):
                    f = f_all[index]
                    recTime,hypocenter,latitude,longitude,nameCh3,dtAccel3,numofPointsAccel3,accel3 = readFilepeer(f,f_name[index])
                    if selected_direction != None:
                        nameCh3 = nameCh3 + "." + selected_direction
                elif any(x + ".VT2" in vfl for x in nsfiles):
                    f = f_all[index]
                    recTime,hypocenter,latitude,longitude,nameCh1,dtVel1,numofPointsVel1,vel1 = readFilepeer(f,f_name[index])
                    if selected_direction != None:
                        nameCh1 = nameCh1 + "." + selected_direction    
                elif any(x + ".VT2" in vfl for x in ewfiles):
                    f = f_all[index]
                    recTime,hypocenter,latitude,longitude,nameCh2,dtVel2,numofPointsVel2,vel2 = readFilepeer(f,f_name[index])
                    if selected_direction != None:
                        nameCh2 = nameCh2 + "." + selected_direction
                elif any(x + ".VT2" in vfl for x in udfiles):
                    f = f_all[index]
                    recTime,hypocenter,latitude,longitude,nameCh3,dtVel3,numofPointsVel3,vel3 = readFilepeer(f,f_name[index])
                    if selected_direction != None:
                        nameCh3 = nameCh3 + "." + selected_direction
                elif any(x + ".DT2" in vfl for x in nsfiles):
                    f = f_all[index]
                    recTime,hypocenter,latitude,longitude,nameCh1,dtDispl1,numofPointsDispl1,displ1 = readFilepeer(f,f_name[index])
                    if selected_direction != None:
                        nameCh1 = nameCh1 + "." + selected_direction
                elif any(x + ".DT2" in vfl for x in ewfiles):
                    f = f_all[index]
                    recTime,hypocenter,latitude,longitude,nameCh2,dtDispl2,numofPointsDispl2,displ2 = readFilepeer(f,f_name[index])
                    if selected_direction != None:
                        nameCh2 = nameCh2 + "." + selected_direction
                elif any(x + ".DT2" in vfl for x in udfiles):
                    f = f_all[index]
                    recTime,hypocenter,latitude,longitude,nameCh3,dtDispl3,numofPointsDispl3,displ3 = readFilepeer(f,f_name[index])
                    if selected_direction != None:
                        nameCh3 = nameCh3 + "." + selected_direction
                else:
                    st.write("Error:", "File not recognized, Try another record or file")
                    st.stop()
        if 'accel2' not in locals() or 'accel3' not in locals() or 'vel2' not in locals() or 'vel3' not in locals() or 'displ2' not in locals() or 'displ3' not in locals():
            st.write("Error:", " Cannot find acceleration data")
            st.stop()
        st.badge("Completed reading Peer files", icon=":material/check:", color="green")
        accel1 = [i * 980.665 for i in accel1]  # Convert to cm/sec^2
        accel2 = [i * 980.665 for i in accel2]
        accel3 = [i * 980.665 for i in accel3]
        unitsAccel1 = unitsAccel2 = unitsAccel3 = "cm/sec2"
        unitsVel1 = unitsVel2 = unitsVel3 = "cm/sec"
        unitsDispl1 = unitsDispl2 = unitsDispl3 = "cm"
        

    if V2c:
        EOF = 0
        for index,vfl in enumerate(f_name):
            placeholder.write("Reading V2c file " + str(index))
            if any(x in vfl for x in ["HNE", "HN1", "HLE"]) and "acc" in vfl:
                f = f_all[index]
                recTime,hypocenter,latitude,longitude,nameCh1,dtAccel1,numofPointsAccel1,accel1 = readFileV2c(f,f_name[index])
            elif any(x in vfl for x in ["HNN", "HN2", "HLN"]) and "acc" in vfl:
                f = f_all[index]
                recTime,hypocenter,latitude,longitude,nameCh2,dtAccel2,numofPointsAccel2,accel2 = readFileV2c(f,f_name[index])
            elif any(x in vfl for x in ["HNZ", "HNZ", "HLZ"]) and "acc" in vfl:
                f = f_all[index]
                recTime,hypocenter,latitude,longitude,nameCh3,dtAccel3,numofPointsAccel3,accel3 = readFileV2c(f,f_name[index])
            elif any(x in vfl for x in ["HNE", "HN1", "HLE"]) and "vel" in vfl:
                f = f_all[index]
                recTime,hypocenter,latitude,longitude,nameCh1,dtVel1,numofPointsVel1,vel1 = readFileV2c(f,f_name[index])
            elif any(x in vfl for x in ["HNN", "HN2", "HLN"]) and "vel" in vfl:
                f = f_all[index]
                recTime,hypocenter,latitude,longitude,nameCh2,dtVel2,numofPointsVel2,vel2 = readFileV2c(f,f_name[index])
            elif any(x in vfl for x in ["HNZ", "HNZ", "HLZ"]) and "vel" in vfl:
                f = f_all[index]
                recTime,hypocenter,latitude,longitude,nameCh3,dtVel3,numofPointsVel3,vel3 = readFileV2c(f,f_name[index])
            elif any(x in vfl for x in ["HNE", "HN1", "HLE"]) and "dis" in vfl:
                f = f_all[index]
                recTime,hypocenter,latitude,longitude,nameCh1,dtDispl1,numofPointsDispl1,displ1 = readFileV2c(f,f_name[index])
            elif any(x in vfl for x in ["HNN", "HN2", "HLN"]) and "dis" in vfl:
                f = f_all[index]
                recTime,hypocenter,latitude,longitude,nameCh2,dtDispl2,numofPointsDispl2,displ2 = readFileV2c(f,f_name[index])
            elif any(x in vfl for x in ["HNZ", "HNZ", "HLZ"]) and "dis" in vfl:
                f = f_all[index]
                recTime,hypocenter,latitude,longitude,nameCh3,dtDispl3,numofPointsDispl3,displ3 = readFileV2c(f,f_name[index])
            else:
                st.write("Error", "File not recognized, exiting")
                exit()
        st.badge("Completed reading V2c files", icon=":material/check:", color="green")
        unitsAccel1 = unitsAccel2 = unitsAccel3 = "cm/sec2"
        unitsVel1 = unitsVel2 = unitsVel3 = "cm/sec"
        unitsDispl1 = unitsDispl2 = unitsDispl3 = "cm"
    elif V2:
        for line in islice(f, 2, 3):   
            recTime = line[:50].strip()
        # print(recTime)

        for line in islice(f, 2, 3):
            stationNo = line[11:17].strip()    
            latlong= line[17:40].strip()
            latitude =float(latlong[:latlong.find(",")-1])
            if latlong[len(latlong)-1:len(latlong)]=="W":
                longitude =float("-"+latlong[latlong.find(",")+1: len(latlong)-1].strip())
            else:
                longitude =float(latlong[latlong.find(",")+1: len(latlong)-1].strip())
            #print(latitude, longitude)
        for line in islice(f, 17, 18):
            nameCh1=line[26:].strip()
        for line in islice(f, 0, 1):
            nameCh1=nameCh1 + line.strip()
            #print(nameCh1)

        for line in islice(f, 20, 21):
            #print(line)
            numofPointsAccel1 = int(line[0: line.lower().find("points")].strip())
            dtAccel1 = float(line[line.lower().find("at ") + 3: line.lower().find(" sec")].strip())
            if '8f10.' in line:
                unitsAccel1 = line[line.lower().find(", in") + 4: line.lower().find(". (")].strip()
            else:
                unitsAccel1 = line[line.lower().find("(units:") + 7: line.lower().find(")")].strip()
        numofLines = lines(numofPointsAccel1)
        accel1 = readchunk(f,numofLines)

        for line in islice(f, 0,1):
            #print(line)
            numofPointsVel1 = int(line[0: line.lower().find("points")].strip())
            dtVel1 = float(line[line.lower().find("at ") + 3: line.lower().find(" sec")].strip())
            unitsVel1 = line[line.lower().find(", in") + 4: line.lower().find(".  (")].strip()
        numofLines = lines(numofPointsVel1)
        vel1 = readchunk(f,numofLines)

        for line in islice(f, 0,1):
            #print(line)
            numofPointsDispl1 = int(line[0: line.lower().find("points")].strip())
            dtDispl1 = float(line[line.lower().find("at ") + 3: line.lower().find(" sec")].strip())
            unitsDispl1 = line[line.lower().find(", in") + 4: line.lower().find(".   ")].strip()
        numofLines = lines(numofPointsDispl1)
        displ1 = readchunk(f,numofLines)

        EOF=1
        for line in islice(f,1,24):
            if line != "":
                EOF = 0
        if EOF == 1:                        
            st.write("End of file reached, 3 channels not found, exiting")
            st.stop()

        for line in islice(f, 0, 1):
            nameCh2=line[26:].strip()
        for line in islice(f, 0, 1):
            nameCh2=nameCh2 + line.strip()
            # print(nameCh2)

        for line in islice(f,1,20):
            i=0

        if EOF ==0:
            for line in islice(f, 0, 1):
                #print(line)
                numofPointsAccel2 = int(line[0: line.lower().find("points")].strip())
                dtAccel2 = float(line[line.lower().find("at ") + 3: line.lower().find(" sec")].strip())
                if '8f10.' in line:
                    unitsAccel2 = line[line.lower().find(", in") + 4: line.lower().find(". (")].strip()
                else:
                    unitsAccel2 = line[line.lower().find("(units:") + 7: line.lower().find(")")].strip()
            numofLines = lines(numofPointsAccel2)
            accel2 = readchunk(f,numofLines)

            for line in islice(f, 0,1):
                #print(line)
                numofPointsVel2 = int(line[0: line.lower().find("points")].strip())
                dtVel2 = float(line[line.lower().find("at ") + 3: line.lower().find(" sec")].strip())
                unitsVel2 = line[line.lower().find(", in") + 4: line.lower().find(".  (")].strip()
            numofLines = lines(numofPointsVel2)
            vel2 = readchunk(f,numofLines)

            for line in islice(f, 0,1):
                #print(line)
                numofPointsDispl2 = int(line[0: line.lower().find("points")].strip())
                dtDispl2 = float(line[line.lower().find("at ") + 3: line.lower().find(" sec")].strip())
                unitsDispl2 = line[line.lower().find(", in") + 4: line.lower().find(".   ")].strip()
            numofLines = lines(numofPointsDispl2)
            displ2 = readchunk(f,numofLines)  

            for line in islice(f,1,24):
                i=0
            for line in islice(f, 0, 1):
                nameCh3=line[26:].strip()
            for line in islice(f, 0, 1):
                nameCh3=nameCh3 + line.strip()
                #print(nameCh3)
            for line in islice(f,1,20):
                i=0    

            for line in islice(f, 0, 1):
                #print(line)
                numofPointsAccel3 = int(line[0: line.lower().find("points")].strip())
                dtAccel3 = float(line[line.lower().find("at ") + 3: line.lower().find(" sec")].strip())
                if '8f10.' in line:
                    unitsAccel3 = line[line.lower().find(", in") + 4: line.lower().find(". (")].strip()
                else:
                    unitsAccel3 = line[line.lower().find("(units:") + 7: line.lower().find(")")].strip()
            numofLines = lines(numofPointsAccel3)
            accel3 = readchunk(f,numofLines)

            for line in islice(f, 0,1):
                #print(line)
                numofPointsVel3 = int(line[0: line.lower().find("points")].strip())
                dtVel3 = float(line[line.lower().find("at ") + 3: line.lower().find(" sec")].strip())
                unitsVel3 = line[line.lower().find(", in") + 4: line.lower().find(".  (")].strip()
            numofLines = lines(numofPointsVel3)
            vel3 = readchunk(f,numofLines)

            for line in islice(f, 0,1):
                #print(line)
                numofPointsDispl3 = int(line[0: line.lower().find("points")].strip())
                dtDispl3 = float(line[line.lower().find("at ") + 3: line.lower().find(" sec")].strip())
                unitsDispl3 = line[line.lower().find(", in") + 4: line.lower().find(".   ")].strip()
            numofLines = lines(numofPointsDispl3)
            displ3 = readchunk(f,numofLines)  
        f.close()
        placeholder.badge("Completed reading V2 file", icon=":material/check:", color="green")
        hypocenter = ""

    sFactor =st.number_input("Scale Value", value=1.0, step=0.1, key="scaleValue ", help="Scale value to apply to the accelerations, velocities and displacements. Default is 1.0, which means no scaling.")
    
    if sFactor != 1.0:
        accel1 = [value * sFactor for value in accel1]
        accel2 = [value * sFactor for value in accel2]
        accel3 = [value * sFactor for value in accel3]
        vel1 = [value * sFactor for value in vel1]
        vel2 = [value * sFactor for value in vel2]
        vel3 = [value * sFactor for value in vel3]
        displ1 = [value * sFactor for value in displ1]
        displ2 = [value * sFactor for value in displ2]
        displ3 = [value * sFactor for value in displ3]

    T1 = np.arange(0.0,numofPointsAccel1*dtAccel1, dtAccel1)
    scale = scaleValue(unitsAccel1) 
    scaledAccel1 = [value*scale for value in accel1]
    if EOF == 0:
        noofpoints=min(len(accel1), len(vel1), len(displ1), len(accel2), len(vel2), len(displ2), len(accel3), len(vel3), len(displ3))

        accel1 = accel1[:noofpoints]; vel1 = vel1[:noofpoints]; displ1 = displ1[:noofpoints]
        accel2 = accel2[:noofpoints]; vel2 = vel2[:noofpoints]; displ2 = displ2[:noofpoints]    
        accel3 = accel3[:noofpoints]; vel3 = vel3[:noofpoints]; displ3 = displ3[:noofpoints]
        numofPointsAccel1 = len(accel1)
        numofPointsAccel2 = len(accel2)
        numofPointsAccel3 = len(accel3)
        T1 = np.arange(0.0,numofPointsAccel1*dtAccel1, dtAccel1)
        T2 = np.arange(0.0,numofPointsAccel2*dtAccel2, dtAccel2)
        T3 = np.arange(0.0,numofPointsAccel3*dtAccel3, dtAccel3)
        T1 = T1[:noofpoints]
        T2 = T2[:noofpoints]    
        T3 = T3[:noofpoints]

        scale = scaleValue(unitsAccel1) 
        scaledAccel1 = [value*scale for value in accel1]
        # print(unitsAccel1, unitsAccel2, unitsAccel3 )
        scale = scaleValue(unitsAccel2) 
        scaledAccel2 = [value*scale for value in accel2]
        scale = scaleValue(unitsAccel3)  
        scaledAccel3 = [value*scale for value in accel3]
    
    st.logo("HXBLogo.png", size="large")
    st.header(recTime)
    if latitude != "" and longitude != "":
        if hypocenter != "":
            st.subheader("Hypocenter: " + str(hypocenter))  
            hypolatlong = hypocenter[:hypocenter.find("H")].strip()
            hypoLatitude = float(hypolatlong[:hypolatlong.find(" ")-1])
            hypoLongitude = float(hypolatlong[hypolatlong.find(" ")+1: len(hypolatlong)-1].strip())
            magnitude = hypocenter[hypocenter.find("M")+3:len(hypocenter)].strip()
            df = pd.DataFrame({"lat":[float(latitude), hypoLatitude], "lon":[float(longitude), hypoLongitude], "color":[[255,0,0],  [0,0,255]], "size":[500, 700], "text": ["Station", "Epicenter, Mw"+magnitude]})
            view = pdk.data_utils.compute_view(df[["lon", "lat"]])
        else:
            df = pd.DataFrame({"lat":[float(latitude)], "lon":[float(longitude)], "color": [[255,0,0]], "size":[500], "text": ["Station"]})
            view = pdk.ViewState(
                latitude=float(latitude),
                longitude=float(longitude),
                zoom=8,)
        # st.map(df, color="color", size = "size", use_container_width=True)  
        
        st.pydeck_chart(
        pdk.Deck(
            map_style=None,
            initial_view_state=view,
            layers=[
                pdk.Layer(
                    "ScatterplotLayer",
                    data=df,
                    get_position=["lon", "lat"],
                    get_color="color",
                    get_radius="size",
                    radiusMinPixels=5,
                    radiusMaxPixels=50,
                    pickable=True,
                    ),
                pdk.Layer(
                    "TextLayer",
                    data=df,
                    get_position=["lon", "lat"],
                    get_color="color",
                    get_text="text",
                    get_size=16,
                    get_text_anchor='"middle"',
                    get_alignment_baseline='"top"',
                    pickable=True,
                    ),
                ],
            )
        )


        c1, c2 =st.columns(2)
        with c1:
            if stationNo != 0 and stationNo.isnumeric():
                st.link_button("See Instrument Details", 'https://www.strongmotioncenter.org/cgi-bin/CESMD/stationhtml.pl?stationID=CE'+stationNo+'&network=CGS')  
        with c2:
            st.link_button("See location of instrument in Google Maps", 'http://www.google.com/maps/place/'+ str(latitude) +','+str(longitude)+'/@'+ str(latitude) +','+str(longitude)+',12z')
    st.subheader("Recorded Values")
    trigger = min(abs(max(accel1, key=abs))/10,abs(max(accel2, key=abs))/10,abs(max(accel3, key=abs))/10,5)
    # print(float(dtAccel1*numofPointsAccel1), float(startlimAccel(trigger)), float(endlimAccel(trigger)))
    values = st.sidebar.slider("Select range of times to use", 0.0, float(dtAccel1*numofPointsAccel1), (float(startlimAccel(trigger)), float(endlimAccel(trigger))), step= 0.1)
    st.sidebar.caption("*Range autoselected using a trigger of " + str(round(trigger*scaleValue(unitsAccel1),3)) + "g")
    starttime, endtime = values
    # width = st.sidebar.slider("plot width", 1, 25, 10)
    # height = st.sidebar.slider("plot height", 1, 10, 8)
    width = 10; height = 8
    c1, c2, c3, c4 = st.columns(4)
    with c1:
        doption = st.selectbox("Plot",("Accel", "Vel", "Disp"),)
    with c4:
        spectrogram = st.toggle("Show Spectrogram", key="accelSpec", help="Spectrograms show the frequency content of the signal over time. This is useful to see how the frequency content changes during the recording.")
    with c2:
        fourier = st.toggle("Show Fourier Spectra", key="accelFourier", help="Fourier spectra show the frequency content of the signal. This is useful to see the dominant frequencies in the recording.")
    with c3:
        spectraldensity = st.toggle("Show Power Spectral Density", key="SpectralDensity", help="Spectral density shows the power of the signal as a function of frequency. This is useful to see how the power of the signal is distributed across frequencies.")    

    if EOF == 1:
        if doption =="Disp":
            rT='Disp (cm)'
            yV = displ1
        elif doption =="Vel":
            rT ='Vel (cm/sec)'
            yV = vel1
        else:
            rT ='Accel (g)'
            yV = scaledAccel1
        fig, ax = plt.subplots(1,1,sharex='col',sharey='all',figsize=(width, height))

        ax.set_xlabel('Time (secs)')
        ax.set_ylabel(rT)
        ax.set_xlim(starttime,endtime)

        ax.set_title(nameCh1)
        ax.plot(T1,yV, label="Channel1", color= 'Red', linewidth=1.0)
        amax=maxaccel(yV, T1); ax.annotate(str(round(amax[1],3)), xy=(amax[0], amax[1]), xytext=(amax[0], amax[1]))
        amin=minaccel(yV, T1); ax.annotate(str(round(amin[1],3)), xy=(amin[0], amin[1]), xytext=(amin[0], amin[1]), verticalalignment='top')
        st.pyplot(fig)
    else:
        fig, ax = plt.subplots(3,1,sharex='col',sharey='all',figsize=(width, height))
        if doption =="Disp":
            rT='Disp (cm)'
            yV1 = displ1; yV2 = displ2; yV3 = displ3
        elif doption =="Vel":
            rT ='Vel (cm/sec)'
            yV1 = vel1; yV2 = vel2; yV3 = vel3
        else:
            rT ='Accel (g)'
            yV1 = scaledAccel1; yV2 = scaledAccel2; yV3 = scaledAccel3; 
        ax[2].set_xlabel('Time (secs)')
        ax[0].set_ylabel(rT)
        ax[1].set_ylabel(rT)
        ax[2].set_ylabel(rT)
        ax[0].set_xlim(starttime,endtime)

        ax[0].set_title(nameCh1)
        ax[0].grid()
        startt = int(starttime/dtAccel1); endt = int(endtime/dtAccel1)
        
        cavaccel1std = cav(T1[startt:endt], scaledAccel1[startt:endt])
        ax[0].plot(T1,yV1, label="Channel1", color= 'Red', linewidth=1.0)
        amax=maxaccel(yV1, T1); ax[0].annotate(str(round(amax[1],3)), xy=(amax[0], amax[1]), xytext=(amax[0], amax[1]))
        amin=minaccel(yV1, T1); ax[0].annotate(str(round(amin[1],3)), xy=(amin[0], amin[1]), xytext=(amin[0], amin[1]), verticalalignment='top')
        ax[0].text(0.97, 0.97, 'CAV(STD) = ' + str(round(cavaccel1std,3))+ "g-sec", horizontalalignment='right', verticalalignment='top', fontsize=9, color ='Blue',transform=ax[0].transAxes)

        ax[1].set_title(nameCh2)
        ax[1].grid()

        cavaccel2std = cav(T1[startt:endt], scaledAccel2[startt:endt])
        # print(len(T1), len(yV2))
        ax[1].plot(T1,yV2, label="Channel2", color= 'Red', linewidth=1.0)
        amax=maxaccel(yV2, T1); ax[1].annotate(str(round(amax[1],3)), xy=(amax[0], amax[1]), xytext=(amax[0], amax[1]))
        amin=minaccel(yV2, T1); ax[1].annotate(str(round(amin[1],3)), xy=(amin[0], amin[1]), xytext=(amin[0], amin[1]), verticalalignment='top')
        ax[1].text(0.97, 0.97, 'CAV(STD) = ' + str(round(cavaccel2std,3))+ "g-sec", horizontalalignment='right', verticalalignment='top', fontsize=9, color ='Blue',transform=ax[1].transAxes)

        ax[2].set_title(nameCh3)
        ax[2].grid()

        cavaccel3std = cav(T1[startt:endt], scaledAccel3[startt:endt])
        # print(len(T1), len(yV3))
        ax[2].plot(T1,yV3, label="Channel3", color= 'Red', linewidth=1.0)
        amax=maxaccel(yV3, T1); ax[2].annotate(str(round(amax[1],3)), xy=(amax[0], amax[1]), xytext=(amax[0], amax[1]))
        amin=minaccel(yV3, T1); ax[2].annotate(str(round(amin[1],3)), xy=(amin[0], amin[1]), xytext=(amin[0], amin[1]), verticalalignment='top')
        ax[2].text(0.97, 0.97, 'CAV(STD) = ' + str(round(cavaccel3std,3))+ "g-sec", horizontalalignment='right', verticalalignment='top', fontsize=9, color ='Blue',transform=ax[2].transAxes)

        st.pyplot(fig)

        @st.cache_data
        def compute_fft(V, dt):
            N = len(V)
            yf = fft(V)
            xf = fftfreq(N, dt)[:N//2]
            return xf, 2.0/N * np.abs(yf[0:N//2])

        if fourier:
            st.badge("Fourier Spectra of signal", color="blue")
            c1, c2 =st.columns(2)
            with c2:
                sfz,efz = st.slider("Select range of frequencies to display", 0.0, float(1/dtAccel1/2), (0.0, float(1/dtAccel1/2)),step=1.0, key="freqRange", help="Select range of frequencies to use for the Fourier spectra. Default is 0 to Nyquist frequency.")

            figfft, axfft = plt.subplots(3,1,sharex='col',sharey='all',figsize=(width, height))
            xf, yf = compute_fft(yV1, dtAccel1)
            axfft[0].plot(xf, yf, color= 'Blue', linewidth=1.0)
            axfft[0].set_xlim(sfz, efz)
            amax=[xf[np.argmax(abs(yf))], max(yf)]; axfft[0].annotate(str(np.round(amax[0],3)) +"Hz", xy=(amax[0], amax[1]), xytext=(amax[0], amax[1]))
            axfft[0].grid()
            axfft[0].ticklabel_format(axis='y', style='sci', scilimits=(0,0))

            xf, yf = compute_fft(yV2, dtAccel2)
            axfft[1].plot(xf, yf, color= 'Blue', linewidth=1.0)
            axfft[1].set_xlim(sfz, efz)
            amax=[xf[np.argmax(abs(yf))], max(yf)]; axfft[1].annotate(str(np.round(amax[0],3)) +"Hz", xy=(amax[0], amax[1]), xytext=(amax[0], amax[1]))
            axfft[1].grid()
            axfft[1].ticklabel_format(axis='y', style='sci', scilimits=(0,0))

            xf, yf = compute_fft(yV3, dtAccel3)
            axfft[2].plot(xf, yf, color= 'Blue', linewidth=1.0)
            axfft[2].set_xlim(sfz, efz)
            amax=[xf[np.argmax(abs(yf))], max(yf)]; axfft[2].annotate(str(np.round(amax[0],3)) +"Hz", xy=(amax[0], amax[1]), xytext=(amax[0], amax[1]))
            axfft[2].grid()
            axfft[2].ticklabel_format(axis='y', style='sci', scilimits=(0,0))
            
            axfft[0].set_title(nameCh1)
            axfft[1].set_title(nameCh2)
            axfft[2].set_title(nameCh3)

            axfft[2].set_xlabel('Frequency [Hz]')
            axfft[0].set_ylabel('Amplitude')
            axfft[1].set_ylabel('Amplitude')        
            axfft[2].set_ylabel('Amplitude')
            st.pyplot(figfft)

        @st.cache_data
        def compute_psd(V, dt):
            fx, Pxx_den = signal.welch(np.array(V), scaling='density', fs=1.0/dt, nperseg=1024)
            return fx, Pxx_den

        if spectraldensity:
            st.badge("Power Spectral Density of signal", color="blue")
            c1, c2 =st.columns(2)
            with c2:
                sfzsd,efzsd = st.slider("Select range of frequencies to display", 0.0, float(1/dtAccel1/2), (0.0, float(1/dtAccel1/2)),step=1.0, key="freqRangesd", help="Select range of frequencies to use for the Power Spectral Density.")
            figpsd, axppsd = plt.subplots(3,1,sharex='col',sharey='all',figsize=(width, height))
            # print(len(yV1), len(yV2), len(yV3))
            fx, Pxx_den = compute_psd(yV1, dtAccel1)
            axppsd[0].semilogy(fx, Pxx_den, color= "Green", linewidth=1.0)
            axppsd[0].set_xlim(sfzsd, efzsd)
            fx, Pxx_den = compute_psd(yV2, dtAccel2)
            axppsd[1].semilogy(fx, Pxx_den,color= "Green", linewidth=1.0)
            axppsd[1].set_xlim(sfzsd, efzsd)
            fx, Pxx_den = compute_psd(yV3, dtAccel3)
            axppsd[2].semilogy(fx, Pxx_den, color= "Green", linewidth=1.0)
            axppsd[2].set_xlim(sfzsd, efzsd)
            axppsd[0].set_title(nameCh1)
            axppsd[1].set_title(nameCh2)
            axppsd[2].set_title(nameCh3)
            axppsd[2].set_xlabel('Frequency [Hz]')
            if doption =="Disp":
                unitspsd = 'PSD [cm**2/Hz]'
            elif doption =="Vel":
                unitspsd = 'PSD [(cm/sec)**2/Hz]'
            else:
                unitspsd = 'PSD [g**2/Hz]'
            
            axppsd[0].set_ylabel(unitspsd)
            axppsd[0].grid()
            axppsd[1].set_ylabel(unitspsd)        
            axppsd[1].grid()
            axppsd[2].set_ylabel(unitspsd)
            axppsd[2].grid()
            st.pyplot(figpsd)


        if spectrogram:
            st.badge("Spectrograms of signal, colors represent intensity in dB", color="blue")
            figspc, axpec = plt.subplots(3,1,sharex='col',sharey='all',figsize=(width, height))
            spectrum, freqs, tm, im =axpec[0].specgram(yV1, Fs=1.0/dtAccel1, vmin=-160, vmax=-20, NFFT=256, noverlap=128,cmap='turbo')
            axpec[0].set_title(nameCh1)
            spectrum, freqs, tm, im =axpec[1].specgram(yV2, Fs=1.0/dtAccel2, vmin=-160, vmax=-20, NFFT=256, noverlap=128,cmap='turbo')
            axpec[1].set_title(nameCh2)
            spectrum, freqs, tm, im =axpec[2].specgram(yV3, Fs=1.0/dtAccel3, vmin=-160, vmax=-20, NFFT=256, noverlap=128,cmap='turbo')
            axpec[2].set_title(nameCh3)
            axpec[0].set_ylabel('Frequency [Hz]')
            axpec[1].set_ylabel('Frequency [Hz]')
            axpec[2].set_ylabel('Frequency [Hz]')
            axpec[2].set_xlabel('Time [sec]')
            axpec[2].set_xlim(starttime,endtime)
            endFreq = 1.0/dtAccel1/2
            axpec[0].set_ylim([0, endFreq])
            axcb = figspc.colorbar(im, ax=axpec.ravel().tolist(), pad=0.1, aspect = 30,location = 'bottom')
            st.pyplot(figspc)






        dfcorr = pd.DataFrame({"Plot 1": yV1, "Plot 2": yV2, "Plot 3": yV3})
        st.badge("Correlation Coefficients", color="blue")
        st.write(dfcorr.corr())
        


        st.subheader("Orbit Plots")
        orbitplot = st.checkbox("Create Orbit Plots", key= 'orbitplt', help = "Orbit plots show the relationship between the two horizontal channels. They are useful to visualize the ground motion in the horizontal plane.")
        if orbitplot:
            ooption = st.selectbox("Orbit Plot Type",("Accel", "Vel", "Disp"),)
            
            if any(x in nameCh1.lower() for x in ["up", "hnz", "-v", "ud"]) :
                if any(x in nameCh2.lower() for x in ["360", "180", "-hnn", "00","-n", "ns","340", "359"]):
                    xa = scaledAccel3.copy(); ya = scaledAccel2.copy(); za = scaledAccel1.copy()
                    xv = vel3.copy(); yv = vel2.copy(); zv = vel1.copy()
                    x = displ3.copy(); y = displ2.copy(); z = displ1.copy()
                    xRec=nameCh3;yRec=nameCh2;zRec=nameCh1
                else:
                    xa = scaledAccel2.copy(); ya = scaledAccel3.copy(); za = scaledAccel1.copy()
                    xv = vel2.copy(); yv = vel3.copy(); zv = vel1.copy()
                    x = displ2.copy(); y = displ3.copy(); z = displ1.copy()
                    xRec=nameCh2;yRec=nameCh3;zRec=nameCh1
            elif  any(x in nameCh2.lower() for x in ["up", "hnz", "-v", "ud"]) :
                if any(x in nameCh1.lower() for x in ["360", "180", "-hnn", "00","-n", "ns","340", "359"]):
                    xa = scaledAccel3.copy(); ya = scaledAccel1.copy(); za = scaledAccel2.copy()
                    xv = vel3.copy(); yv = vel1.copy(); zv = vel2.copy()
                    x = displ3.copy(); y = displ1.copy(); z = displ2.copy()
                    xRec=nameCh3;yRec=nameCh1;zRec=nameCh2
                else:
                    xa = scaledAccel1.copy(); ya = scaledAccel3.copy(); za = scaledAccel2.copy()
                    xv = vel1.copy(); yv = vel3.copy(); zv = vel2.copy()
                    x = displ1.copy(); y = displ3.copy(); z = displ2.copy()
                    xRec=nameCh1;yRec=nameCh3;zRec=nameCh2

            elif  any(x in nameCh3.lower() for x in ["up", "hnz", "-v", "ud"]) :
                
                if any(x in nameCh1.lower() for x in ["360", "180", "-hnn", "00","-n", "ns","340", "359"]):
                    xa = scaledAccel2.copy(); ya = scaledAccel1.copy(); za = scaledAccel3.copy()
                    xv = vel2.copy(); yv = vel1.copy(); zv = vel3.copy()
                    x = displ2.copy(); y = displ1.copy(); z = displ3.copy()
                    xRec=nameCh2;yRec=nameCh1;zRec=nameCh3
                    # print(xRec, yRec, zRec)
                    
                else:
                    xa = scaledAccel1.copy(); ya = scaledAccel2.copy(); za = scaledAccel3.copy()
                    xv = vel1.copy(); yv = vel2.copy(); zv = vel3.copy()
                    x = displ1.copy(); y = displ2.copy(); z = displ3.copy()
                    xRec=nameCh1;yRec=nameCh2;zRec=nameCh3
                    
            
            if "360" in yRec or "HNN" in yRec or "359" in yRec:  
                yRec = yRec.replace("360 Deg", "NS")
            elif "180" in yRec:
                ya[:]=[i*-1 for i in ya[:]]
                yv[:]=[i*-1 for i in yv[:]]
                y[:]=[i*-1 for i in y[:]]
                yRec = yRec.replace("180 Deg", "NS")
            
            if "90" in xRec or "HNE" in xRec:
                xRec = xRec.replace("90 Deg", "EW")
            elif "270" in xRec or "250" in xRec :
                xa[:]=[i*-1 for i in xa[:]]
                xv[:]=[i*-1 for i in xv[:]]
                x[:]=[i*-1 for i in x[:]]
                xRec = xRec.replace("270 Deg", "EW")
            
            if ooption =="Disp":
                rT='Disp (cm)'
                yV = displ1
                orx = x; ory = y
            elif ooption =="Vel":
                rT ='Vel (cm/sec)'
                yV = vel1
                orx = xv; ory = yv
            else:
                rT ='Accel (g)'
                yV = scaledAccel1
                orx = xa; ory = ya
            
            rotate = st.checkbox("Flip axis", key="rotate", help="If checked, the orbit plot will be rotated to align with the cardinal directions. This is useful if the channels are not aligned with the cardinal directions.")
            if rotate:
                orx, ory = ory, orx
                xRec, yRec = yRec, xRec
                    
            fig4, ax = plt.subplots(1,1,figsize=(width, width))
            ax.set_title("Orbit plot for " + ooption)
            orbitplotfn()
            st.pyplot(fig4)
            st.write('Note: Orbit plots can be misleading - ' \
            'points on the curves are resultant at a given time but are not the maximum resultant in that direction.' \
            ' The maximum resultant in each direction is indicated by the orange dashed line on the plot.')



        st.subheader("Arias Intensity")
        arias = st.checkbox("Create Arias Intensity", key='ariasintensity', help="Arias Intensity is a measure of the strength of a ground motion. D5-75 and D5-95 are included which are the time intervals between 5% and 75% and 5% and 95% of the Arias Intensity, respectively.")

        if arias:
            if "anim" in st.session_state:
                st.session_state.anim = False
  
            arias1 = np.cumsum(np.square(accel1)*dtAccel1*np.pi/2/980.665/100)
            arias2 = np.cumsum(np.square(accel2)*dtAccel2*np.pi/2/980.665/100)
            arias3 = np.cumsum(np.square(accel3)*dtAccel3*np.pi/2/980.665/100)
            

            ariasmax= max(np.max(arias1), np.max(arias2), np.max(arias3))
            figA, axA = plt.subplots(3,1,sharex='col',sharey='all',figsize=(width, height))
            
            def ariasfn(arias, ax, title, ariasmax): 
                normarias = arias/np.max(arias)
                ax.plot(T1,arias, label=title, color= 'Red', linewidth=1.0)
                ax.set_ylim([0, ariasmax])
                ax.set_xlim(starttime,endtime)
                ax.text(0.97, 0.97, 'D5-75 = ' + str(round(T1[np.argmax(normarias > 0.75)] - T1[np.argmax(normarias > 0.05)],3)), horizontalalignment='right', verticalalignment='top', fontsize=9, color ='Blue',transform=ax.transAxes)
                ax.text(0.97, 0.90, 'D5-95 = ' + str(round(T1[np.argmax(normarias > 0.95)] - T1[np.argmax(normarias > 0.05)],3)), horizontalalignment='right', verticalalignment='top', fontsize=9, color ='Green',transform=ax.transAxes)
                ax.add_patch(patches.Rectangle((T1[np.argmax(normarias > 0.05)], 0.0),T1[np.argmax(normarias > 0.75)] - T1[np.argmax(normarias > 0.05)],ariasmax,fill=True, color = 'Blue', alpha = 0.3) ) 
                ax.add_patch(patches.Rectangle((T1[np.argmax(normarias > 0.05)], 0.0),T1[np.argmax(normarias > 0.95)] - T1[np.argmax(normarias > 0.05)],ariasmax,fill=True, color = 'Green', alpha = 0.3) ) 
                ax.set_ylabel('Arias Intensity (m/s)')
                ax.grid()
                return 

            axA[0].set_title(nameCh1)
            ariasfn(arias1, axA[0], "Channel1", ariasmax)

            axA[1].set_title(nameCh2)
            ariasfn(arias2, axA[1], "Channel2", ariasmax)

            axA[2].set_title(nameCh3)
            ariasfn(arias3, axA[2], "Channel3", ariasmax)
            st.pyplot(figA)

            durt = st.toggle("Create D5-75 and D5-95 as a function of period")
            if durt:    
                xi = 0.02
                df = 1.0/dtAccel1
                T = np.logspace(-2,1,200)
                xiarias = st.number_input("Damping used", value = 0.05, min_value = 0.0, step = 0.01)
                loglogArias = st.checkbox("Log-Log Plot", key='loglogArias', help="If checked, D5-75 will be plotted in log-log scale. Otherwise, it will be linear scale.")
                figB, axB = plt.subplots(3,1,sharex='col',sharey='all',figsize=(width, height))
                sa1 = durt_function(accel1, df, T, xiarias)
                sa2 = durt_function(accel2, df, T, xiarias)
                sa3 = durt_function(accel3, df, T, xiarias)
                if loglogArias:
                    axB[0].loglog(T,sa1[0,:], label='D5-75')
                    axB[0].loglog(T,sa1[1,:], label='D5-95')
                    axB[1].loglog(T,sa2[0,:], label='D5-75')
                    axB[1].loglog(T,sa2[1,:], label='D5-95')
                    axB[2].loglog(T,sa3[0,:], label='D5-75')
                    axB[2].loglog(T,sa3[1,:], label='D5-95')
                else:
                    axB[0].plot(T,sa1[0,:], label='D5-75')
                    axB[0].plot(T,sa1[1,:], label='D5-95')
                    axB[1].plot(T,sa2[0,:], label='D5-75')
                    axB[1].plot(T,sa2[1,:], label='D5-95')
                    axB[2].plot(T,sa3[0,:], label='D5-75')
                    axB[2].plot(T,sa3[1,:], label='D5-95')
                axB[0].grid()
                axB[0].set_title(nameCh1)
                axB[0].legend()
                axB[1].grid()
                axB[1].set_title(nameCh2)
                axB[1].legend()
                axB[2].grid()   
                axB[2].set_title(nameCh3)
                axB[2].set_xlabel('Period (secs)')
                axB[2].legend()
                st.pyplot(figB)
                

        
        st.subheader("Response Spectra")
        tab1, tab2, tab3, tab4 = st.tabs(["Type of Spectra", "Damping", "End Period", "Plot Type"])
        with tab1:
            option = st.selectbox("Type of Spectra",("Accel", "Vel", "Disp"),)
        with tab2:
            xiStr = st.text_input("Damping values (separate with commas)",str("0.02, 0.03, 0.05"))
            xi =[float(i) for i in xiStr.split(",")]
        with tab3:
            endPeriod = st.number_input("End Period for Spectra", value = 6.0, min_value = 5.0, step = 0.5)
        with tab4:
            loglog = st.checkbox("Log-Log Plot", key='loglogSpectra', help="If checked, the response spectra will be plotted in log-log scale. Otherwise, it will be linear scale.")
        st.divider()
        tT = np.concatenate( (np.arange(0.05, 0.1, 0.005) , np.arange (0.1, 0.5, 0.01) , np.arange (0.5, 1, 0.02) , np.arange (1, endPeriod, 0.05) ) ) # Time vector for the spectral response
        freq = 1/tT # Frequency vector
        df = 1.0/dtAccel1

        RefPaper = "An Examination of the Reasonses for, and Variability of, the Differences between Spectral Acceleration and Pseudo Response Spectra - E Thompson and D Boore, EERI Spectra"
        ttt1, ttt2 = st.columns(2)
        with ttt1:
            respsec = st.checkbox("Create Response Spectra", key = 'respSpectra', help="if checked, response spectra will be created with option selected above")
        with ttt2:
            respsec4 = st.toggle("Create Absolute SA to Absolute PSA ratio", key='PSASA', help="Compare Absolute Spectral Acceleration to Absolute Pseudo-acceleration" + " (Ref: " + RefPaper + ")")
        
        if respsec:
            if "anim" in st.session_state:
                st.session_state.anim = False
            sAll = np.zeros((3,len(xi),len(tT)))

            yaxislimit = round(accelim(scaledAccel1, scaledAccel2, scaledAccel3)*1.1,2)
            nyaxislimit = 0.0 - yaxislimit
            fig2, ax = plt.subplots(3,1,sharex='col',sharey='all',figsize=(width, height))

            if option =="Disp":
                rT='SD'
                rL= 'SD (cm)'
                rU = 'cm'
            elif option =="Vel":
                rT ='SV'
                rL= 'SV (cm/sec)'
                rU = 'cm/sec'
            else:
                rT ='SA'
                rL ='SA (g)'
                rU ='g'

            ax[0].set_title(nameCh1)
            resSpectrafn(accel1,ax[0],rU,rT,0,loglog)
            ax[0].legend()
            
            ax[1].set_title(nameCh2)
            resSpectrafn(accel2,ax[1],rU,rT,1,loglog)
            ax[1].legend()

            ax[2].set_title(nameCh3)
            resSpectrafn(accel3,ax[2],rU,rT,2,loglog)
            ax[2].set_xlabel('Period (secs)')
            ax[2].legend()
            st.pyplot(fig2)

            if respsec4:
                if "anim" in st.session_state:
                    st.session_state.anim = False
                rL = "Ratio of Absolute SA to Absolute PSA"
                fig4, ax = plt.subplots(3,1,sharex='col',sharey='all',figsize=(width, height*2.5))
                ax[0].set_title(nameCh1)
                resPSASAfns(accel1,ax[0],'g','PSASA',0,loglog)
                ax[0].legend()
                ax[1].set_title(nameCh2)
                resPSASAfns(accel2,ax[1],'g','PSASA',1,loglog)
                ax[1].legend()
                ax[2].set_title(nameCh3)
                resPSASAfns(accel3,ax[2],'g','PSASA',2,loglog)
                ax[2].set_xlabel('Period (secs)')
                ax[2].legend()
                st.pyplot(fig4)

        respec3 = st.checkbox("Create PSA vs Disp Spectra", key='PSArespec3')
        if respec3:
            if "anim" in st.session_state:
                st.session_state.anim = False
            deflt = int(len(xi)/2)
            cc1,cc2 = st.tabs(["Damping ratio", "Number of points"])
            with cc1:
                dampoption = st.selectbox("Pick one damping ratio",xi,index=deflt)
            with cc2:
                numpts= int(st.text_input("Number of Points to use",str("200")))
            fig5, ax = plt.subplots(3,1,figsize=(width, height*2.5))
            ax[0].set_title(nameCh1)
            adrs(accel1, ax[0])
            ax[0].set_ylabel('Peak PSA (g)')

            ax[1].set_title(nameCh2)
            adrs(accel2, ax[1])
            ax[1].set_ylabel('Peak PSA (g)')

            ax[2].set_title(nameCh3)
            adrs(accel3, ax[2])
            ax[2].set_ylabel('Peak PSA (g)')

            st.pyplot(fig5)



        respsec2 = st.checkbox("Create Tripartite Spectra", key='TripartiteSpectra', help = "Tripartite spectra show the relative displacement, velocity and acceleration all on one graph.")
        if respsec2:
            if "anim" in st.session_state:
                st.session_state.anim = False
            fig3, ax = plt.subplots(3,1,sharex='col',sharey='all',figsize=(width, height*1.5))
            ax[0].set_title(nameCh1)
            resTripSpectrafn(accel1,ax[0])
            ax[0].legend(loc='upper right')
            ax[1].set_title(nameCh2)
            resTripSpectrafn(accel2,ax[1])
            ax[1].legend(loc='upper right')
            ax[2].set_title(nameCh3)
            resTripSpectrafn(accel3,ax[2]) 
            ax[2].legend(loc='upper right')
            ax[2].set_xlabel('Period (secs)')
            st.pyplot(fig3)

        rotD50 = st.checkbox("Create Acceleration RotD50 Spectra (ASI,SI,DSI included)", key='rotD50Spectra', help= "RotD50 = Median value of the geometric mean of the two horizontalcomponents rotated through all nonredundant period-independent angles (Boore et al., 2006)")

        if rotD50:
            if "anim" in st.session_state:
                st.session_state.anim = False
            deflt = int(len(xi)/2)
            dampoption = st.selectbox("Pick one damping ratio",xi,index=deflt, key="dampingRotD50")
            
            if latitude =="" or longitude =="":
                st.write("No latitude and longitude information in file. ASCE 7-22 spectra cannot be generated without latitude and longitude information for the site.")
                asce7 = False
            else:
                asce7 = st.toggle("Plot ASCE 7-22 Spectra for comparison?", key="ASCEdampingRotD50", help="If checked, ASCE7-22 spectra will be included on the RotD50 plot for comparison, do not use for latitudes/longitudes outside US" )

            if asce7:
                st.write("Select parameters to generate ASCE 7-22 spectra")
                c1, c2 =st.columns(2)
                with c1:
                    t1, t2 = st.tabs(["Shear Wave Velocity", "Site Class"])
                    with t1:
                        swv = st.number_input("Shear Wave Velocity (ft/s)",value = 0.0, step = 100.0, min_value = 0.0, key="swvss")
                        st.write("Note: Shear Wave Velocity of 0.0 will use Site Class selection to generate spectra")

                    with t2:
                        placeholder = st.empty()
                        siteClassList=["A","B","BC","C","CD","D","DE","E", "Default"]
                        siteclass = st.selectbox("Site Class",siteClassList,index = 8, key="siteclass")
                        if swv != 0:
                            st.write("Note: Clear Shear Wave Velocity to 0.0 to use generate spectra via site class")
                with c2:
                    RiskCategoryList=["I","II","III","IV"]
                    riskc = st.selectbox("Risk Category",RiskCategoryList, index = RiskCategoryList.index("IV"), key="riskcategory")

                sitecl = siteclass
                if swv != 0.0:
                    try:
                        shearwavevel = float(swv)
                    except ValueError:
                        st.write("Invalid Shear Wave Velocity:"+ "Enter shear wave velocity in ft/sec and try again")
                        st.stop()
                    if shearwavevel==0:
                        st.write("Invalid Shear Wave Velocity:"+ "Enter a non-zero shear wave velocity in ft/sec and try again")
                        st.stop()
                    shearwavevellimits = [('F',0.0),('E',500.0),('DE',700.0),('D',1000.0),('CD',1450.0),('C',2100.0),('BC',3000.0),('B',5000.0),('A',1000000.0)]
                    for a, b in shearwavevellimits:
                        if shearwavevel <= b:
                            sitecl = a
                            break   

                st.write("Site Class used for ASCE 7-22 Spectra: " + sitecl)
    

            fig6, ax = plt.subplots(1,1,figsize=(width, height))
            ax.set_title("RotD50 Spectra")
            res = st.button("This is a computational intensive process \nand will take some time (3 to 10 mins)\nContinue?",on_click= click_button,type="primary", key="rotD50Button")
            if st.session_state.clicked:
                rot50text = on_clickRotD50(ax,dampoption)

    st.subheader("Download Accelerations")
    wch1 = st.checkbox("Download Acceleration " + nameCh1, key='wch1')
    if EOF == 1:
        wch2 = wch3 = False
    else:
        wch2 = st.checkbox("Download Accelertaion " + nameCh2, key='wch2')
        wch3 = st.checkbox("Download Acceleration " + nameCh3, key='wch3')
    if wch1 or wch2 or wch3:
        text_contents = saveFile()
        st.download_button("Save Acceleration file", text_contents, file_name="accelerations.csv",mime="text/csv",)

    if EOF != 1:
        if respsec:
            st.subheader("Download Response Spectra")
            rch1 = st.checkbox("Download Spectrum " + nameCh1, key='rch1')
            rch2 = st.checkbox("Download Spectrum" + nameCh2, key='rch2')
            rch3 = st.checkbox("Download Spectrum " + nameCh3, key='rch3')
            if rch1 or rch2 or rch3:
                text_contents = rsaveFile()
                st.download_button("Save Response Spectra file", text_contents, file_name="respspectra.csv",mime="text/csv",)
        if rotD50:
            if 'rot50text' in locals():
                st.subheader("Download RotD00, Geomean, RotD50 and RotD100 Spectra")
                st.download_button("Save RotD00, Geomean, RotD50 and RotD100 Spectra file", rot50text, file_name="rotd50spectra.csv",mime="text/csv",)


    if EOF != 1:
        st.divider()
        st.subheader("Animation")
        anim = st.checkbox("Create Animation (recommend unchecking all other options)", key='anim')
        if anim:

            st.write("This animation shows the recorded displacement in the three channels")
            d3animate()


