import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import os
from util._230113u_plt_FWHM import _plt_FWHM2
from util._230113u_plt_FWHM import _plt_FWHM3
from matplotlib.ticker import ScalarFormatter
from util._221121u_find_FWHM import _find_FWHM2
from util._250624u_pulse_shape import _get_pulse_shape
"""
pulse intensity
"""
I = pd.read_excel('C:\\Users\\Administrator\\OneDrive\\桌面\\强度值.xlsx', sheet_name='Sheet1', usecols='B')
I = I.values.flatten()
N = 2**20 
it = np.zeros(N)
I = np.concatenate((it,I,it))
A = np.sqrt(np.abs(I))
t = pd.read_excel('C:\\Users\\Administrator\\OneDrive\\桌面\\强度值.xlsx', sheet_name='Sheet1', usecols='A')
t = t.values.flatten()
t = t*1e-15
dt = t[1]-t[0]
m = len(I)
twidth = m*dt
t = np.linspace(-twidth/2,twidth/2,m)

"""
pulse phase
"""
phase = pd.read_excel('C:\\Users\\Administrator\\OneDrive\\桌面\\相位值.xlsx', sheet_name='Sheet1', usecols='A')
phase = phase.values.flatten()
phase = np.concatenate((it,phase,it))
dp = [0] * len(t)
A = A*np.exp(1j*phase)
# AA = np.abs(A)/np.max(np.abs(A))
# phase = np.angle(A)
# phase = np.unwrap(phase)
# for p in range(1,m-1):
#     dp[p] = (phase[p+1]-phase[p-1])/(2*dt)
#     dp[0] = dp[1]
#     dp[-1] = dp[-2]
#     dp = np.array(dp)


A = pd.read_excel('data\\mpc\\articel\\Plot_Data of gaussian.xlsx', sheet_name='Sheet1', usecols='B',dtype=complex)
A = np.array(A.iloc[:,0].to_list())
t = pd.read_excel('data\\mpc\\articel\\Plot_Data of gaussian.xlsx', sheet_name='Sheet1', usecols='A')
t = np.array(t.iloc[:,0].to_list())*1e-15
k = len(t)
dt = t[1]-t[0]
print("dt:",dt)
# A1 = np.abs(A)/np.max(np.abs(A))
Aw0 = np.fft.fftshift(np.fft.fft(A))
Aw = np.abs(Aw0)
At1= np.fft.ifftshift(np.fft.ifft(Aw))
At1 = np.abs(At1)/np.max(np.abs(At1))
w = np.linspace(-np.pi/dt,np.pi/dt,k)
w = np.array(w)
"""
光栅压缩
"""
l_step = 3
G = np.linspace(-2e-29,-0.5e-29,1000)
# for i in range(len(G)):
#     TOD = 0
#     GVD = G[i]
#     Dt = 1j/2*GVD*w**2-1j/6*TOD*w**3
#     D = np.exp(l_step*Dt)
#     Aw1 = Aw0*D
#     At = np.fft.ifft(np.fft.ifftshift(Aw1))
#     At = np.abs(At)/np.max(np.abs(At))
#     plt.figure(figsize=(6,9),constrained_layout=True)
#     plt.plot(t,At**2)
#     plt.xlabel("Time (s)")
#     plt.ylabel("Amplitude")
#     plt.xlim(-3e-14,3e-14)

#     _plt_FWHM3(t, At**2, 'fs', scientific_notation=False, color='r')

#     plt.tight_layout()
#     f = os.path.join('data\\mpc\\grating_plot\\', f'grating_plot_NO{i+1}.png')
#     plt.savefig(f)
#     plt.close()
#     print("No.",i)


# ax1 = plt.gca()
# ax1.plot(t,AA**2)
# ax1.set_xlabel('t')
# ax1.set_ylabel('Amplitude')
# _plt_FWHM3(t, AA**2, 'fs', scientific_notation=False, color='black')

# ax2 = ax1.twinx()
# ax2.plot(t,dp)
# ax2.set_ylabel('chirp',color='g')
# ax2.tick_params(axis='y', labelcolor='g')

plt.figure(figsize=(6,9),constrained_layout=True)
plt.plot(t,At1**2)
_plt_FWHM3(t, At1**2, 'fs', scientific_notation=False, color='darkorange')
plt.xlabel('Time (fs)')
plt.ylabel('Intensity (a.u.)')
plt.title('FTL of pre-chirped pulse')
plt.show()