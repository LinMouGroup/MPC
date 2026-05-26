import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import os
from util._230113u_plt_FWHM import _plt_FWHM2
from util._230113u_plt_FWHM import _plt_FWHM3
from matplotlib.ticker import ScalarFormatter
from util._221121u_find_FWHM import _find_FWHM2


t0 = 30e-15
wavelength = 800e-9
c = 3e8
n = 2**13
twidth = float(wavelength * n/ 2 /c)
print("twidth: ", twidth)
w0 = 2 * np.pi * c / wavelength
T = np.linspace(-twidth / 2, twidth / 2, n)
print("T: ", T)
dT = T[1] - T[0]
m1 = len(T)

"""
\item 根据奈奎斯特采样定律生成频率序列
"""
w = np.linspace(-np.pi/dT,np.pi/dT,n)
lamda0 = wavelength
lamda = 2 * np.pi * c/ w
print("lamda: ", lamda)
"""
\begin{itemize}
\item 以中心波长为中心，进行波长切片操作，生成合适的波长序列
"""

lamda_min = 1*1e-9
lamda_max = 1600*1e-9
index_min = np.argmin(np.abs(lamda - lamda_min))
index_max = np.argmin(np.abs(lamda - lamda_max))
lamda = lamda[index_max:index_min]
lamda_interplot = np.flip(np.linspace(lamda[0], lamda[-1], n))
lamda_interplot = lamda_interplot-400*1e-9
print("lamda_interplot: ", lamda_interplot)
dl1 = lamda_interplot[1] - lamda_interplot[0]
print("dl1: ", dl1)

L=5
p1 = 150
rep_rate = 10000
u=p1/rep_rate
zz=L

r=500*1e-6
n2 = 0.2*0.37e-24
Aeff = np.pi*r**2*0.476574
gamma = n2 * w0 / c/Aeff
s = gamma/w0
t0 = 30e-15
C0 = 1.0607*u/t0#3*u/2/1.414/t0
C = -4*C0/t0**2#-6*u/1.414/t0**3
Ai = (1-2*C*s*zz*T-np.sqrt(1-4*C*s*T*zz-8*C0*C*s**2*zz**2))/(4*C*s**2*zz**2)#C0+1/2*C*T**2+C**2*s*zz*T**3
dis = 1-4*C*s*T*zz-8*C0*C*s**2*zz**2
Ai = np.where(dis >=0,(1-2*C*s*zz*T-np.sqrt(1-4*C*s*T*zz-8*C0*C*s**2*zz**2))/(4*C*s**2*zz**2),0)
Ai[Ai<0]= 0
Ai=np.array(Ai,dtype=np.float64)
# co = [C**2*s*zz,1/2*C,0,C0]
# ro = np.roots(co)
# ro.sort()
# print("ro: ", ro)
# Ai = np.where((T>=ro[0])&(T<=ro[1]),Ai,0)
Ai = Ai/np.max(Ai)
A = np.sqrt(Ai)
AW = AW = np.fft.fftshift(np.fft.fft(A))

AW_0 = np.abs(AW)/np.max(np.abs(AW))
AT_0 = np.abs(A)/np.max(np.abs(A))


plt.subplot(2,2,1)
plt.plot(lamda_interplot,AW_0,'b')
plt.xlabel('Wavelength (m)')
plt.ylabel('Amplitude')
plt.legend(['Input spectrum','Output spectrum'],loc='upper left')
_plt_FWHM2(lamda_interplot, AW_0, 'nm', scientific_notation=False, color='r')
plt.xlim(700*1e-9, 900*1e-9)



"""
\item 绘制时域脉冲
"""
plt.subplot(2,2,2)
ax1 = plt.gca()
ax1.plot(T,A)
ax1.set_xlabel('Time (s)')
ax1.set_ylabel('Amplitude')
ax1.legend(['Input pulse','Output pulse','FTL pulse'],loc='upper left')
_plt_FWHM3(T, A, 'fs', scientific_notation=False, color='r')
ax1.set_xlim(-5e-14,5e-14)

plt.subplot(2,2,3)
plt.plot(lamda_interplot,AW_0,'b')
plt.xlabel('Wavelength (m)')
plt.ylabel('Amplitude')
plt.legend(['Input spectrum','Output spectrum'],loc='upper left')
_plt_FWHM2(lamda_interplot, AW_0, 'nm', scientific_notation=False, color='r')
plt.xlim(700*1e-9, 900*1e-9)


plt.subplot(2,2,4)
plt.plot(lamda_interplot,AW_0,'b')
plt.xlabel('Wavelength (m)')
plt.ylabel('Amplitude')
plt.legend(['Input spectrum','Output spectrum'],loc='upper left')
_plt_FWHM2(lamda_interplot, AW_0, 'nm', scientific_notation=False, color='r')
plt.xlim(700*1e-9, 900*1e-9)
plt.show()

