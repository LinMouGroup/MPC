"""
\documentclass[UTF8]{ctexart}
\pagestyle{plain}
\title{\_250326\_multipass\_cell.py documentation}
\author{
唐琦，许思源，高卫，林华\\
tangqi2023@opt.ac.cn
}
\date{2025-3-26}
\begin{document}
\ctexset{section/format=\Large\fangsong}
\ctexset{subsection/format=\large\fangsong}
\fangsong
\maketitle
\textbf{目标}:
用分布傅里叶算法模拟超短脉冲在mpc中传播的过程，并计算光的FWHM。

\section{导入包和辅助函数}
"""
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp

from util._250410u_gas_type import _get_air_type
from util._250624u_pulse_shape import _get_pulse_shape
from util._230113u_plt_FWHM import _plt_FWHM2
from util._230113u_plt_FWHM import _plt_FWHM3
from matplotlib.ticker import ScalarFormatter
from util._221121u_find_FWHM import _find_FWHM2
from scipy import signal

"""
\section{定义class: \textbf{\textit{Pipe}}}
"""

class Pipe():
    
    def __init__(self, setting):
        self.setting = setting
    
    """
    \subsection{定义辅助函数：\textbf{\textit{multipass\_cell}}}
    """
    def multipass_cell(self):

        """
        \begin{enumerate}
        \item 准备用户输入
        """
        wavelength = self.setting['center_wavelength (nm)']*1e-9
        p1 = self.setting['average_power (w)']
        c = 3e8 #单位是m/s
        L = self.setting['mpc_length (mm)'] * 1e-3
        t0 = self.setting['initial_pulse (fs)']*1e-15
        bar = self.setting['pressure_gas (bar)']
        rep_rate = self.setting['repeat_frequency (Hz)']
        gas_type = self.setting['gas_type']
        u = p1/rep_rate
        print("u: ", u)
        
        """
        \begin{itemize}
        \item 调用气体类型函数获得气体参数
        """
        n1, n2, GVD, TOD = _get_air_type(gas_type)
        n2 = n2 * bar
        """
        \end{itemize}
        """

        """
        \item 计算波长范围
        """
        # n = 2**13
        # twidth = float(wavelength * n/ 2 /c)
        # print("twidth: ", twidth)
        w0 = 2 * np.pi * c / wavelength
        # T = np.linspace(-twidth / 2, twidth / 2, n)
        # dT = T[1] - T[0]
        # print("dT: ", dT)
        # m1 = len(T)

        dT = 1e-16
        n = 2**13
        twidth = n*dT
        print("twidth: ", twidth)
        T = np.linspace(-twidth/2,twidth/2,n)
        m1 = len(T)

        """
        \item 根据奈奎斯特采样定律生成频率序列
        """
        w = np.arange(-np.pi/dT,np.pi/dT,2*np.pi/m1/dT)
        w = np.array(w)
        lamda0 = self.setting['center_wavelength (nm)']*1e-9
        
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
        lamda_interplot = lamda_interplot-400*1e-9+372*1e-9
        print("lamda_interplot: ", lamda_interplot)

    
        """
        \end{itemize}
        """

        """
        \item 生成光斑数据
        """
        step = 6000
        r=500*1e-6

        """
        \item 定义克尔效应和电离参数
        """
        l_step = L / step
        k0 = n1 * w0 / c
        Aeff = np.pi*r**2*0.476574
        gamma = n2 * w0 / c/Aeff
        s = gamma/w0
        alpha1 = 0
        
        """
        \item 开始分步傅里叶
        \begin{itemize}
        \item 初始化光脉冲
        """
        pulse_shape = self.setting['pulse_shape']
        A,C = _get_pulse_shape(pulse_shape,T,t0,L,s,u)
        AW = np.fft.fftshift(np.fft.fft(A))
        print("AW: ", AW)
        A0 = A#*np.exp(1j*5e26*T**2)
        # A1 = A*np.exp(1j*5e26*T**2)
        # A22 = (np.abs(A)/np.max(np.abs(A)))**2
        if pulse_shape == 'gaussian':
            Dt_plot = pd.DataFrame({'wavelength(nm)': np.round(T*1e15,2),  'intensity(a.u)': np.round(A0,5) })
            Dt_plot.to_excel(os.path.join('data\\mpc\\Data_plot\\pulse_gaussian\\', f'Plot_Data of gaussian.xlsx'), sheet_name='Sheet1', index=False)
        elif pulse_shape == 'chirp':
            Dt_plot = pd.DataFrame({'wavelength(nm)': np.round(T*1e15,2),  'intensity(a.u)': np.round(A0,5) })
            Dt_plot.to_excel(os.path.join('data\\mpc\\Data_plot\\pulse_chirp\\', f'Plot_Data of chirp.xlsx'), sheet_name='Sheet1', index=False)
        print("A0: ", A0)
        
        """
        \item 定义线性算子
        """
        Dt = -alpha1/2+1j/2*GVD*w**2-1j/6*TOD*w**3
        D = np.exp(l_step/2*Dt)

        """
        \item 定义后续用到的数组
        """
        dA3 = [0] * len(T)
        dA2 = [0] * len(T)
        dp = [0] * len(T)
        ddp = [0] * len(T)
        B_integral = []
        P_integral = []
        ti = 0
        spectrum_plot = []
        FWHM1 = []

        """
        \item 开始循环计算一通内的一个空间微元
        """
        for Num in range(step):
            I1 = p1/rep_rate/t0 #峰值功率
            """
            \item 开始在频域中计算线性项
            """
            Aw0 = np.fft.fftshift(np.fft.fft(A0))
            Aw1 = Aw0*D
            AT1 = np.fft.ifft(np.fft.ifftshift(Aw1))
            
            """
            \item 在时域中计算非线性项
            """
            
            M = len(T)
            A2 = np.abs(AT1)**2
            A3 = np.abs(AT1)**2 * AT1

            """
            \item 利用差分法计算光脉冲对于延时的一阶导数
            """
            for p in range(1,M-1):
                dA3[p] = (A3[p+1]-A3[p-1])/(2*dT)
                dA2[p] = (A2[p+1]-A2[p-1])/(2*dT)
            dA3[0] = dA3[1]
            dA3[-1] = dA3[-2]
            dA2[0] = dA2[1]
            dA2[-1] = dA2[-2]
            AT1[AT1==0] = 1e-10#数值计算中防止出现对0取对数的情况而进行的操作
            dA2 = np.array(dA2)
            #下式中括号中的第二项提出去了一个AT1，因为现在在构造算子，最后的解是AT1乘以指数算子。
            Ntak1 = 1j * gamma * I1 * (A2 +1j/ w0 / AT1 * dA3 )#只考虑了自相位调制和自陡峭效应
                
            """
            \item pd.series.ffill()函数用于填充空白数据，使得数据连续,但是不支持复数类型，所以将实部和虚部分别填充
            """
            def ffill_complex(arr):
                real = np.array(pd.Series(np.real(arr)).ffill())
                imag = np.array(pd.Series(np.imag(arr)).ffill())
                return real + 1j * imag

            Nonlinear = Ntak1 
            nn = np.exp(l_step * Nonlinear)
            nn = ffill_complex(nn)
            AT2 = AT1 * nn
            AW2 = np.fft.fftshift(np.fft.fft(AT2))
            AW3 = AW2*D
            AT3 = np.fft.ifft(np.fft.ifftshift(AW3))
            A0 = AT3
        
        phase = np.angle(AT3)
        phase = np.unwrap(phase)
        for p in range(1,M-1):
            dp[p] = (phase[p+1]-phase[p-1])/(2*dT)
        dp[0] = dp[1]
        dp[-1] = dp[-2]
        dp = np.array(dp)
        AW3 = np.array(AW3)
        spectrum_plot.append(AW3)
        AW_4 = (np.abs(AW3)/np.max(np.abs(AW3)))**2
        
            
            
        """
        \end{itemize}
        \item 计算傅里叶变换极限脉宽
        """
        AW_0 = np.abs(AW)/np.max(np.abs(AW))
        AW_3 = np.abs(AW3)/np.max(np.abs(AW3))
        AT_0 = (np.abs(A)/np.max(np.abs(A)))**2
        AT_3 = (np.abs(AT3)/np.max(np.abs(AT3)))**2
        c0 = 299792458
        lamda_interplot0 = lamda_interplot
        Ilamda = AW_3
        Ett = np.fft.ifftshift(np.fft.ifft(Ilamda))
        Ett = np.abs(Ett)**2
        Ett = Ett/np.max(Ett)
        v = c0 / lamda_interplot0
        #v0 = c0 / lamda0
        Nv = len(v)
        v[0:Nv] = v[Nv-1::-1]
        Ilamda[0:Nv] = Ilamda[Nv-1::-1]
        dv = 1e10
        lv = len(v)
        print("lv: ", lv)
        lIamda = len(Ilamda)
        print("lIamda: ", lIamda)
        v1 = np.arange(v[0],v[-1],dv)
        Iv = np.interp(v1,v,Ilamda)

        

        """
        \begin{itemize}
        \item 增加时域分辨率
        \end{itemize}
        """
        # N = 2**15 
        # iv = np.zeros(N)
        # Iv = np.concatenate((iv,Iv,iv))
        # Ew = Iv
        # num = len(Ew)
        # t = np.linspace(-1/2/dv,1/2/dv-1/dv/num,num)
        # t = t
        # Et = np.fft.ifftshift(np.fft.ifft(Ew))
        # It = np.abs(Et)**2
        # It = It/np.max(It)
        # print("It: ", It)
        
        """
        \item 画图
        """
        

        plt.figure(figsize=(12,9),constrained_layout=True)

        """
        \begin{itemize}
        \item 绘制光谱图
        """
        plt.subplot(1,2,1)
        D_plot = pd.DataFrame({'wavelength(nm)': np.round(lamda_interplot,2),  'intensity(a.u)': np.round(AW_4,5) })
        D_plot.to_excel(os.path.join('data\\mpc\\articel\\', f'Plot_Data of spectrum.xlsx'), sheet_name='Sheet1', index=False)
        plt.subplot(1,2,1)
        plt.plot(lamda_interplot,AW_0,'r',lamda_interplot,AW_4,'b')
        plt.xlabel('Wavelength (m)')
        plt.ylabel('Amplitude')
        plt.title('spectrum')
        plt.legend(['Input spectrum','Output spectrum'],loc='upper left')
        _plt_FWHM2(lamda_interplot, AW_4, 'nm', scientific_notation=False, color='r')
        #plt.xlim(600*1e9, 1000*1e9)

        """
        \item 保存画图数据
        """
        
        if pulse_shape == 'gaussian':
            D_plot = pd.DataFrame({'wavelength(nm)': np.round(lamda_interplot*1e9,2),  'intensity(a.u)': np.round(AW3,5) })
            D_plot.to_excel(os.path.join('data\\mpc\\Data_plot\\spectrum_gaussian\\', f'Plot_Data of gaussian.xlsx'), sheet_name='Sheet1', index=False)
        elif pulse_shape == 'chirp':
            D_plot = pd.DataFrame({'wavelength(nm)': np.round(lamda_interplot*1e9,2),  'intensity(a.u)': np.round(AW3,5) })
            D_plot.to_excel(os.path.join('data\\mpc\\Data_plot\\spectrum_chirp\\', f'Plot_Data of chirp.xlsx'), sheet_name='Sheet1', index=False)
        elif pulse_shape == 'linear':
            D_plot = pd.DataFrame({'wavelength(nm)': np.round(lamda_interplot*1e9,2),  'intensity(a.u)': np.round(AW3,5) })
            D_plot.to_excel(os.path.join('data\\mpc\\Data_plot\\spectrum_chirp\\', f'Plot_Data of chirp.xlsx'), sheet_name='Sheet1', index=False)
        else:
            print("Error: pulse shape is not defined")

        A_plot = pd.DataFrame({'time(fs)': np.round(T*1e15,2),  'intensity(a.u)': np.round(AT_3,5) ,'dp':np.round(dp,5)})
        A_plot.to_excel(os.path.join('data\\mpc\\articel\\', f'Plot_Data of gaussian.xlsx'), sheet_name='Sheet1', index=False)

        """
        \item 绘制时域脉冲
        """
        plt.subplot(1,2,2)
        ax1 = plt.gca()
        ax1.plot(T,AT_0,'k',T,AT_3,'r',T,Ett,'--b',linewidth = 1.5)
        ax1.set_xlabel('t(s)')
        ax1.set_ylabel('Amplitude')
        ax1.set_title('pulse shape')
        ax1.legend(['Input pulse','Output pulse','FTL pulse'],loc='upper left')
        _plt_FWHM3(T, Ett, 'fs', scientific_notation=False, color='black')
        ax1.set_xlim(-4*1e-14,4*1e-14)

        ax2 = ax1.twinx()
        ax2.plot(T,dp,'--k',linewidth = 1.5)
        ax2.set_ylim(-0.5*1e16,0.5*1e16)
        ax2.set_ylabel('chirp')
        ax2.tick_params(axis='y')
        """
        \item FTL数据因为和其他光谱和脉冲数据长度不一致，所以单独保存
        """

        #D_FTL = pd.DataFrame({'time(fs)': t, 'FTL_Pulse': It})
        #D_FTL.to_excel(os.path.join('data\\mpc\\Data_plot\\FTL_Pulse\\', f'FTL of NO{ti+1}.xlsx'), sheet_name='Sheet1', index=False)

       

        """
        \item 保存图片
        """
        f = os.path.join('data\\mpc\\Plot_Output\\', f'mpc_pass{ti+1}.png')
        plt.savefig(f)
        plt.close()
        FWHM, r1, r2=_find_FWHM2(T, Ett)
        FWHM1.append(FWHM)
        
        dp_FTL=pd.DataFrame({'number of pass': range(1,ti+2), 'FTL_Pulse': FWHM1})
        dp_FTL.to_excel(os.path.join('data\\mpc\\Data_plot\\FTL_Pass\\',f'FTL_pass{ti+1}.xlsx'), sheet_name='Sheet1', index=False)

        """
        \end{itemize}
        """
        
            

"""
\end{document}
"""           
