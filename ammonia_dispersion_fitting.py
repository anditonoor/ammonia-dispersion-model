# -*- coding: utf-8 -*-
"""
Created on Wed Sep 20 10:29:26 2023

@author: ANDITO
"""
import numpy as np
import matplotlib.pyplot as plt
import math
from scipy.optimize import least_squares as lsq

Mr = 17
Hz=[80,60] #tinggi sumber A dan B, m (data contoh)
z =0
R= 0.082 #Latm/molK

nx=251
ny=251
xmin = -2500
xmax = 2500
ymin = -2500
ymax = 2500
xspan=np.linspace(xmin,xmax,nx)
yspan=np.linspace(ymin,ymax,ny)
#%% Data untuk Fitting (DATA CONTOH, bukan data pabrik)
QmA=np.array([5.0,5.5,4.5,6.0,5.2])
QmB=np.array([1.0,0.8,1.2,0.9,1.1])
Suhu=[30,31,32,29,30]
Angin=[1.5,2.0,2.5,1.8,2.2]
Cdata=np.array([0.0074, 0.0038, 0.0052, 0.0049, 0.0052])
cond = 0
stabAtm = 1
#%% Pemilihan Kuadran
sudut = 45
if sudut <= 90:
    kuad = 1
elif sudut <= 180:
    kuad = 2
elif sudut <= 270:
    kuad = 3
elif sudut <= 360:
    kuad = 4

#%% Perhitungan Konsentrasi
def conc(Hz,Qm,factorx,factory,T,angin,faktor):
    def funtau(x,stabAtm,cond):
        if cond==0:#Rural
            tawYdat = [0.22*x*(1+0.0001*x)**(-0.5),\
                        faktor[0]*x*(1+0.0001*x)**(-0.5),\
                        0.11*x*(1+0.0001*x)**(-0.5),\
                        0.08*x*(1+0.0001*x)**(-0.5),\
                        0.06*x*(1+0.0001*x)**(-0.5),\
                        0.04*x*(1+0.0001*x)**(-0.5),]
            tawYhit = tawYdat[stabAtm]
            #ulangi untuk tawZ
            tawZdat = [0.20*x,\
                        faktor[1]*x,\
                        0.08*x*(1+0.0002*x)**(-0.5),\
                        0.06*x*(1+0.0015*x)**(-0.5),\
                        0.03*x*(1+0.0003*x)**(-1),\
                        0.016*x*(1+0.0003*x)**(-1),]
            tawZhit = tawZdat[stabAtm]
            tauOut = [tawYhit,tawZhit]
        elif cond==1:#Urban
            tawYdat = [0.32*x*(1+0.0004*x)**(-0.5),\
                        #faktory*x*(1+0.0004*x)**(-0.5),\
                        0.22*x*(1+0.0004*x)**(-0.5),\
                        0.16*x*(1+0.0004*x)**(-0.5),\
                        0.11*x*(1+0.0004*x)**(-0.5),\
                        0.11*x*(1+0.0004*x)**(-0.5),]
            tawYhit = tawYdat[stabAtm]
            #ulangi untuk tawZ
            tawZdat = [0.24*x*(1+0.001*x)**(-0.5),\
                        #faktorz*x*(1+0.001*x)**(-0.5),\
                        0.20*x,\
                        0.14*x*(1+0.0003*x)**(-0.5),\
                        0.08*x*(1+0.0015*x)**(-0.5),\
                        0.08*x*(1+0.0015*x)**(-0.5),]
            tawZhit = tawZdat[stabAtm]
            tauOut = [tawYhit,tawZhit]
        return tauOut
    
    def funconc(xi,yi,stabAtm,cond):
        xi = abs(xi)
        yi = abs(yi)
        tauy=funtau(xi,stabAtm,cond)[0]
        tauz=funtau(xi,stabAtm,cond)[1]
        A=Qm/(2*np.pi*tauy*tauz*angin)
        B=np.exp(-1/2*(yi/tauy)**2)
        C= np.exp(-1/2*((z-Hz)/tauz)**2)
        D=np.exp(-1/2*((z+Hz)/tauz)**2)
        PPM=A*B*(C+D)*1/Mr*R*(T+273.15)/1*1000
        return PPM
    sudrad = math.radians(sudut)
    chasil = np.zeros([ny, nx])
    for i in range(nx):
        for j in range(ny):
            xi = xspan[i]+factory
            yi = yspan[j]-factorx
            pos = np.ceil(np.dot([[math.cos(sudrad), -math.sin(sudrad)], [math.sin(sudrad), math.cos(sudrad)]], [xi, yi]))
            xirot = pos[0]
            yirot = pos[1]
            chasil[i, j] = funconc(xirot, yirot,stabAtm,cond) 
    return chasil

#%% SELECTION SUMBER A
def SELECT_A(Hz,Qm,factorx,factory,u,T,faktor):
    chasil=conc(Hz,Qm,factorx,factory,T,u,faktor)
    for i in range(nx): #bawah
        for j in range(ny): #samping
            if kuad == 1:
                if 0<=sudut<70:
                    if 0<=i<=0.45*nx and 0.5*ny<=j<=ny:
                          chasil[i,j] =1*chasil[i,j]
                    else:
                        chasil[i,j] =0*chasil[i,j]
                else:
                    if 0<=i<=0.6*nx and 0.7*ny<=j<=ny:
                          chasil[i,j] =1*chasil[i,j]
                    else:
                        chasil[i,j] =0*chasil[i,j]
            if kuad == 2:
                if 90<sudut<140:
                    if 0.3*nx<=i<=nx and 0.65*ny<=j<=ny:
                          chasil[i,j] =1*chasil[i,j]
                    else:
                        chasil[i,j] =0*chasil[i,j]
                else:
                    if 0.47*nx<=i<=nx and 0.3*ny<=j<=ny:
                          chasil[i,j] =1*chasil[i,j]
                    else:
                        chasil[i,j] =0*chasil[i,j]
            if kuad == 3:
                if 180<sudut<=240:
                    if 0.45*nx<=i<=nx and 0*ny<=j<=0.9*ny:
                          chasil[i,j] =1*chasil[i,j]
                    else:
                        chasil[i,j] =0*chasil[i,j]
                else:
                    if 0.2*nx<=i<=nx and 0<=j<=0.7*ny:
                          chasil[i,j] =1*chasil[i,j]
                    else:
                        chasil[i,j] =0*chasil[i,j]
            if kuad == 4:
                if 310<=sudut<=360:
                    if 0<=i<=0.45*nx and 0<=j<=0.9*ny:
                          chasil[i,j] =1*chasil[i,j]
                    else:
                        chasil[i,j] =0*chasil[i,j]
                else:
                    if 0<=i<=0.67*nx and 0<=j<=0.75*ny:
                          chasil[i,j] =1*chasil[i,j]
                    else:
                        chasil[i,j] =0*chasil[i,j]
    return chasil
#%% SELECTION SUMBER B
def SELECT_B(Hz,Qm,factorx,factory,u,T,faktor):
    chasil=conc(Hz,Qm,factorx,factory,T,u,faktor)
    for i in range(nx): #bawah
        for j in range(ny): #samping
            if kuad == 1:
                if 0<=sudut<=67:
                    if 0<=i<=0.55*nx and 0.3*ny<=j<=ny:
                          chasil[i,j] =1*chasil[i,j]
                    else:
                        chasil[i,j] =0*chasil[i,j]
                else:
                    if 0<=i<=0.75*nx and 0.5*ny<=j<=ny:
                          chasil[i,j] =1*chasil[i,j]
                    else:
                        chasil[i,j] =0*chasil[i,j]
            if kuad == 2:
                if 90<sudut<=150:
                    if 0.3*nx<=i<=nx and 0.5*ny<=j<=ny:
                          chasil[i,j] =1*chasil[i,j]
                    else:
                        chasil[i,j] =0*chasil[i,j]
                else:
                    if 0.55*nx<=i<=nx and 0.3*ny<=j<=ny:
                          chasil[i,j] =1*chasil[i,j]
                    else:
                        chasil[i,j] =0*chasil[i,j]
            if kuad == 3:
                if 180<sudut<=235:
                    if 0.55*nx<=i<=nx and 0<=j<=0.67*ny:
                          chasil[i,j] =1*chasil[i,j]
                    else:
                        chasil[i,j] =0*chasil[i,j]
                else:
                    if 0.30*nx<=i<=nx and 0<=j<=0.5*ny:
                          chasil[i,j] =1*chasil[i,j]
                    else:
                        chasil[i,j] =0*chasil[i,j]
            if kuad == 4:
                if 270<sudut<=330:
                    if 0<=i<=0.67*nx and 0<=j<=0.5*ny:
                          chasil[i,j] =1*chasil[i,j]
                    else:
                        chasil[i,j] =0*chasil[i,j]
                else:
                    if 0<=i<=0.55*nx and 0<=j<=0.75*ny:
                          chasil[i,j] =1*chasil[i,j]
                    else:
                        chasil[i,j] =0*chasil[i,j]
    return chasil
#%%PLOT HASIL
def obj(faktor,Angin,QmA,QmB,Suhu):
    Csim=np.zeros(len(Angin))
    for i in range(len(Angin)):
        C_A = SELECT_A(Hz[0],QmA[i],1000,300,Angin[i],Suhu[i],faktor)
        C_B = SELECT_B(Hz[1],QmB[i],100,-300,Angin[i],Suhu[i],faktor)
        Ctotal=C_A+C_B
        Csim[i]=Ctotal[95,170]
    SSE=sum((Csim-Cdata)**2)
    return SSE
a0=np.array([0.16,0.12])
#faktory=0.16,1,0.0001,0.5
#faktorz=0.12
#Main Solver
faksim=lsq(obj,a0,args=(Angin,QmA,QmB,Suhu),xtol=1e-5)
a1=faksim.x[0]
a2=faksim.x[1]
Csim=np.zeros(len(Angin))
for i in range(len(Angin)):
    C_A = SELECT_A(Hz[0],QmA[i],1000,300,Angin[i],Suhu[i],faksim.x)
    C_B = SELECT_B(Hz[1],QmB[i],100,-300,Angin[i],Suhu[i],faksim.x)
    Ctotal=C_A+C_B
    Csim[i]=Ctotal[95,170]
error=abs((Cdata-Csim)/Cdata)
print('Koefisien hasil fitting:',a1,a2)
print('Error tiap data:',error)
#%%PLOT HASIL
C_A = SELECT_A(Hz[0],QmA[0],1000,300,Angin[0],Suhu[0],faksim.x)
C_B = SELECT_B(Hz[1],QmB[0],100,-300,Angin[0],Suhu[0],faksim.x)
plt.rcParams['font.family']= 'times new roman'
plt.title('Sebaran Emisi Amonia (Data Contoh)')
plt.grid()
Ctotal=C_A+C_B
Ctotal[Ctotal <= 0.0001] = np.nan
plt.imshow(Ctotal,cmap='jet',extent=[-yspan[-1],yspan[-1],xspan[-1],-xspan[-1]],alpha=0.4)
plt.xlabel('Jarak, (m)')
plt.ylabel('Jarak, (m)')
colorbar = plt.colorbar()
colorbar.set_label('Concentration Level,ppm')
plt.savefig('hasil_simulasi.png',dpi=200)