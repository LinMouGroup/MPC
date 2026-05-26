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
dT = 1e-16
twidth = n*dT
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


lamda = 2 * np.pi * c / w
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

"""
导入高斯脉冲和预啁啾脉冲数据
"""
l_step = 3
G = np.linspace(-2e-29,-1e-29,500)
GE_w = pd.read_excel('data//mpc//Data_plot//spectrum_gaussian//Plot_Data of gaussian.xlsx', sheet_name='Sheet1', usecols='B',dtype=complex)
GE_w = np.array(GE_w.iloc[:,0].to_list())
CE_w = pd.read_excel('data//mpc//Data_plot//spectrum_chirp//Plot_Data of chirp.xlsx', sheet_name='Sheet1', usecols='B',dtype=complex)
CE_w = np.array(CE_w.iloc[:,0].to_list())


Gt = pd.read_excel('data//mpc//Data_plot//pulse_gaussian//Plot_Data of gaussian.xlsx', sheet_name='Sheet1', usecols='B',dtype=complex)
Gt = np.array(Gt.iloc[:,0].to_list())
Gt = np.abs(Gt)**2
Ct = pd.read_excel('data//mpc//Data_plot//pulse_chirp//Plot_Data of chirp.xlsx', sheet_name='Sheet1', usecols='B',dtype=complex)
Ct = np.array(Ct.iloc[:,0].to_list())
Ct = np.abs(Ct)**2
"""
选择合适的二阶色散范围，寻找补偿的最窄脉宽
"""
for i in range(len(G)):
    GVD = G[i]
    TOD = 0
    Dt = 1j/2*GVD*w**2-1j/6*TOD*w**3
    D = np.exp(l_step*Dt)
    
    """
    \end{itemize}
    \item 计算傅里叶变换极限脉宽
    """
    
    c0 = 299792458
    lamda_interplot0 = lamda_interplot

    
    GEw2 = GE_w*D
    GE_t1 = np.fft.ifft(np.fft.ifftshift(GE_w))
    GE_t2 = np.fft.ifft(np.fft.ifftshift(GEw2)) 
    

    GE_t1 = np.abs(GE_t1)#输入光栅高斯脉冲
    GE_t2 = np.abs(GE_t2)#输出光栅高斯脉冲
    GE_t1 = GE_t1**2
    GE_t1 = GE_t1/np.max(GE_t1)
    GE_t2 = GE_t2**2
    GE_t2 = GE_t2/np.max(GE_t2)
    
    GEw1 = np.abs(GE_w)/np.max(np.abs(GE_w))
    GEw2 = np.abs(GEw2)/np.max(np.abs(GEw2))

    CEw2 = CE_w*D
    CE_t1 = np.fft.ifft(np.fft.ifftshift(CE_w))#输入光栅预啁啾脉冲
    CE_t2 = np.fft.ifft(np.fft.ifftshift(CEw2))#输出光栅预啁啾脉冲

    CE_t1 = np.abs(CE_t1)
    CE_t2 = np.abs(CE_t2)
    CE_t1 = CE_t1**2
    CE_t1 = CE_t1/np.max(CE_t1)
    CE_t2 = CE_t2**2
    CE_t2 = CE_t2/np.max(CE_t2)
    
    CEw1 = np.abs(CE_w)/np.max(np.abs(CE_w))
    CEw2 = np.abs(CEw2)/np.max(np.abs(CEw2))

    lamda_w = pd.read_excel('data//mpc//Data_plot//Plot_Data of NO1.xlsx', sheet_name='Sheet1', usecols='A')
    lamda_w = np.array(lamda_w.iloc[:,0].to_list())
    print("NO:",i)

    """
    增加时域分辨率
    """
    # c0 = 299792458
    # lamda_interplot0 = lamda_interplot
    # Ilamda = CEw2
    # v = c0 / lamda_interplot0
    # #v0 = c0 / lamda0
    # Nv = len(v)
    # v[0:Nv] = v[Nv-1::-1]
    # Ilamda[0:Nv] = Ilamda[Nv-1::-1]
    # dv = 1e10
    # v1 = np.arange(v[0],v[-1],dv)
    # Iv = np.interp(v1,v,Ilamda)
    # N = 2**15 
    # iv = np.zeros(N)
    # Iv = np.concatenate((iv,Iv,iv))
    # N = 2**15 
    # iv = np.zeros(N)
    # Iv = np.concatenate((iv,Iv,iv))
    # Ew = Iv
    # num = len(Ew)
    # t = np.linspace(-1/2/dv,1/2/dv-1/dv/num,num)
    # Et = np.fft.fftshift(np.fft.fft(Ew))
    # It = np.abs(Et)
    # It = It/np.max(It)
    



    plt.figure(figsize=(12,9),constrained_layout=False)
    ax1 = plt.subplot(1,2,1)
    ax1.plot(T,Gt,'k',T, GE_t2,'--k',linewidth=2)
    ax1.set_xlim(-4e-14, 4e-14)
    ax1.set_xlabel('Time (s)')
    ax1.set_ylabel('Amplitude (a.u.)')
    ax1.set_title('Time Domain')
    #_plt_FWHM3(T, GE_t2, 'fs', scientific_notation=False, color='r')

    ax2 = plt.subplot(1,2,2)
    ax2.plot(T,Ct,'k',T, CE_t2,'--k',linewidth=2)
    ax2.set_xlim(-4e-14, 4e-14)
    ax2.set_xlabel('Time (s)')
    ax2.set_ylabel('Amplitude (a.u.)')
    ax2.set_title('Time Domain')
    






    # plt.subplot(1,2,1)
    # plt.plot(T,Gt,'k',T, GE_t2,'b',linewidth=3)
    # plt.xlim(-2.3e-14, 2.3e-14)
    # plt.xlabel('Time (s)')
    # plt.ylabel('Amplitude (a.u.)')
    # plt.title('Time Domain')
    #_plt_FWHM3(T, GE_t2, 'fs', scientific_notation=False, color='r')

    # plt.subplot(1,2,2)
    # plt.plot(T, Ct,'k',T, CE_t2,'b',linewidth=3)
    # plt.xlim(-2.3e-14, 2.3e-14)
    # plt.xlabel('Time (s)')
    # plt.ylabel('Amplitude (a.u.)')
    # plt.title('Time Domain')



    # plt.subplot(1,2,2)
    # plt.plot(T, CE_t2)
    # plt.xlim(-5e-14, 5e-14)
    # plt.xlabel('Time (s)')
    # plt.ylabel('Amplitude (a.u.)')
    # plt.title('Time Domain')
    # plt.legend(['G_compensated','C_Compensated'])
    
    #_plt_FWHM3(T, CE_t2, 'fs', scientific_notation=False, color='r')

    f = os.path.join('data\\mpc\\grating_plot\\', f'grating_plot_NO{i+1}.png')
    plt.savefig(f)
    plt.close()
    