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
from util._230113u_plt_FWHM import _plt_FWHM
from matplotlib.ticker import ScalarFormatter
from util._221121u_find_FWHM import _find_FWHM2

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
        wavelength = self.setting['center_wavelength (nm)']
        p1 = self.setting['average_power (w)']
        c = 299.792458 #单位是nm/fs
        times = self.setting['number_of_passes']
        L = self.setting['mpc_length (mm)'] * 1e6
        t0 = self.setting['initial_pulse (fs)']
        R = self.setting['radius_curvature (mm)'] * 1e6
        bar = self.setting['pressure_gas (bar)']
        rep_rate = self.setting['repeat_frequency (Hz)']
        gas_type = self.setting['gas_type']
        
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
        n = 2**13#2**15
        #twidth = int(wavelength * n / 2 /c)#5e6
        twidth = 5e6
        w0 = 2 * np.pi * c / wavelength
        T = np.linspace(-twidth / 2, twidth / 2, n)
        dT = T[1] - T[0]
        print("dT: ", dT)
        m1 = len(T)

        """
        \item 根据奈奎斯特采样定律生成频率序列
        """
        w = np.arange(-np.pi/dT,np.pi/dT,2*np.pi/m1/dT)
        w = np.array(w)
        lamda0 = self.setting['center_wavelength (nm)']
        lamda = 2 * np.pi * c / w
        print("lamda:",lamda)

        """
        \begin{itemize}
        \item 以中心波长为中心，进行波长切片操作，生成合适的波长序列
        """
        
        # lamda_min = 100
        # lamda_max = 4020
        # index_min = np.argmin(np.abs(lamda - lamda_min))
        # print("index_min: ", index_min)
        # index_max = np.argmin(np.abs(lamda - lamda_max))
        # print("index_max: ", index_max)
        # lamda = lamda[index_max:index_min]
        # lamda_interplot = np.flip(np.linspace(lamda[0], lamda[-1], n))
        # lamda_interplot = lamda_interplot-982.5



        
        lamda_min = 1500
        lamda_max = 367500
        index_min = np.argmin(np.abs(lamda - lamda_min))
        print("index_min: ", index_min)
        index_max = np.argmin(np.abs(lamda - lamda_max))
        print("index_max: ", index_max)
        lamda = lamda[index_max:index_min]
        lamda_interplot = np.flip(np.linspace(lamda[0], lamda[-1], n))
        lamda_interplot = lamda_interplot-982.5-364841
        # #lamda_interplot = np.linspace(600, 1460, n)
        

        print("lamda_interplot: ", lamda_interplot)
        """
        \end{itemize}
        """

        """
        \item 生成光斑数据
        """
        step = 3000
        x = np.linspace(-L/2, L/2, int(step))
        l_cell = np.linspace(-L/2*1e-9, L/2 * 1e-9, step)
        R_w0 = np.sqrt(wavelength*L*np.sqrt(2*R/L-1)/(2*np.pi))
        R_wm = R_w0*np.sqrt(1 + (wavelength**2) * (x**2)/(np.pi*R_w0**2)**2)
        plt.plot(l_cell, R_wm * 1e-6, 'r')
        plt.xlabel('Distance (m)')
        plt.ylabel('Radius of spot (mm)')
        plt.title('Radius of spot')
        f = os.path.join('data\\mpc\\Data_Spot', 'Radius of spot.png')
        plt.savefig(f)
        plt.close()
        R_wm = pd.DataFrame({'ColumnA': l_cell, 'ColumnB': R_wm})#腔长单位为m，光斑半径单位为nm
        R_wm.to_excel(os.path.join('data\\mpc\\Data_Spot', 'R_wm.xlsx'), sheet_name='Sheet1', index=False)
        stepr = pd.read_excel('data\\mpc\\Data_Spot\\R_wm.xlsx', sheet_name='Sheet1', usecols='B')
        r = np.array(stepr.iloc[:,0].to_list())

        """
        \item 定义克尔效应和电离参数
        """
        l_step = L / step
        k0 = n1 * w0 / c
        gamma = n2 * w0 / c
        sigmaKar = 7.51e8
        Uiar = 21.564* 1.6 * 1e-4#12.1 * 1.6 * 1e-4 #空气中的第一电离能，单位换算成J
        Kar = 18#(Uiar * 1e-15)%(hbar * w0 * 1e15) + 1
        print("Kar: ", Kar)
        sigmaar = 8.4e-8#5.4e-6
        rou_ntar = 2.68e-2 * bar#0.54e-2 * bar
        etaar = sigmaar/Uiar
        rou_c = 1.11/(wavelength*1e-3)**2
        alpha1 = 0
        Ra = 0.05
        
        """
        \item 开始分步傅里叶
        \begin{itemize}
        \item 初始化光脉冲
        """
        #A= np.exp(-4*np.log(2)*(T/t0)**2)
        pulse_shape = self.setting['pulse_shape']
        s=1
        u=1
        A,C = _get_pulse_shape(pulse_shape,T,t0,L,s,u)

        AW = np.fft.fftshift(np.fft.fft(A))
        A0 = A
        

        """
        \item 定义线性算子
        """
        Dt = -alpha1/2+1j/2*GVD*w**2-1j/6*TOD*w**3
        D = np.exp(l_step/2*Dt)

        """
        \item 定义后续用到的数组
        """
        N_ear = []
        Aeff = [0] * len(r)
        I1 = [0] * len(r)
        I_maxar = [0] * len(I1)
        rou = [0] * len(T)
        dA3 = [0] * len(T)
        dA2 = [0] * len(T)
        dp = [0] * len(T)
        drou1 = [0] * len(T)
        B_integral = []
        B_plasma = [0] * times
        P_plasma = [0] * times
        P_integral = []
        ti = 0
        spectrum_plot = []
        FWHM1 = []

        """
        \item 开始每通的循环计算
        """
        for ti in range(times):
            print("ti: ", ti)
            B_kerrar = [0] * (ti+1)
            P_plasma = [0] * (ti+1)
            


            """
            \item 开始循环计算一通内的一个空间微元
            """
            for Num in range(step):
                Aeff[Num] = np.pi*r[Num]**2
                energy = p1/rep_rate #+ ti*0.045
                I1[Num] = energy/Aeff[Num]/(2e-9) #光场振幅
                """
                \item 开始在频域中计算线性项
                """
                Aw0 = np.fft.fftshift(np.fft.fft(A0))
                Aw1 = Aw0*D
                AT1 = np.fft.ifft(np.fft.ifftshift(Aw1))
                """
                \item 在时域中计算非线性项
                """
                WIar = sigmaKar*(I1[Num]*np.abs(AT1)**2)**Kar
                rou[0] = 0
                M = len(T)
                for trou in range(1,M):
                    rou[trou] = rou[trou-1] + dT * (WIar[trou-1] * (rou_ntar-rou[trou-1]) + etaar * rou[trou-1] * I1[Num] * np.abs(AT1[trou-1])**2)
                N_ear.append(np.max(np.max(rou))*1e27)
                rou1 = rou * AT1
                A2 = np.abs(AT1)**2
                A3 = np.abs(AT1)**2 * AT1

                """
                \item 利用差分法计算光脉冲对于延时的一阶导数
                """
                for p in range(1,M-1):
                    dA3[p] = (A3[p+1]-A3[p-1])/(2*dT)
                    dA2[p] = (A2[p+1]-A2[p-1])/(2*dT)
                    drou1[p] = (rou1[p+1]-rou1[p-1])/(2*dT)
                dA3[0] = dA3[1]
                dA3[-1] = dA3[-2]
                dA2[0] = dA2[1]
                dA2[-1] = dA2[-2]
                drou1[0] = drou1[1]
                drou1[-1] = drou1[-2]
                AT1[AT1==0] = 1e-10#数值计算中防止出现对0取对数的情况而进行的操作
                dA2 = np.array(dA2)
                #下式中括号中的第二项提出去了一个AT1，因为现在在构造算子，最后的解是AT1乘以指数算子。
                Ntak1 = 1j * gamma * I1[Num] * (A2 + 1j/ w0 / AT1 * dA3 - 0*Ra * dA2)#只考虑了自相位调制和自陡峭效应，没有考虑拉曼效应

                PI1 = -1j * k0 / (2 * n1 * rou_c) * (rou - 1j / (AT1 * w0) * drou1) #T的逆算符，采用泰勒展开计算
                rou = np.array(rou)
                PI2 = -sigmaar / 2 * rou
                PI3 = -Uiar * WIar * (rou_ntar - rou) / (2 * (I1[Num] * (np.abs(AT1)**2)))
                Npla = PI1 + PI2 + PI3
                
                """
                \item pd.series.ffill()函数用于填充空白数据，使得数据连续,但是不支持复数类型，所以将实部和虚部分别填充
                """
                def ffill_complex(arr):
                    real = np.array(pd.Series(np.real(arr)).ffill())
                    imag = np.array(pd.Series(np.imag(arr)).ffill())
                    return real + 1j * imag

                Nonlinear = Ntak1 + Npla
                Nonlinear = ffill_complex(Nonlinear)

                nn = np.exp(l_step * Nonlinear)
                AT2 = AT1 * nn
                AW2 = np.fft.fftshift(np.fft.fft(AT2))

                AW3 = AW2 * D
                AT3 = np.fft.ifft(np.fft.ifftshift(AW3))
                A0 = AT3
                I_maxar[Num] = I1[Num] * np.max(np.max(np.abs(A0)**2))#峰值功率密度
            phase = np.angle(A0)
            phase = np.unwrap(phase)
            print("phase: ", phase)
            for p in range(1,M-1):
                dp[p] = (phase[p+1]-phase[p-1])/(2*dT)
            dp[0] = dp[1]
            dp[-1] = dp[-2]
            dp = np.array(dp)
            print("dp: ", dp)
            I_maxar = np.array(I_maxar)
            B_kerrar[ti] = (2 * np.pi/wavelength)*np.sum(n2 * I_maxar * l_step)#计算每一通的B积分
            print("B_kerrar: ", B_kerrar[ti])
            B_integral.append(B_kerrar[ti])
            m = 9.1e-31
            e_electron = 1.6e-19
            N_ear = np.array(N_ear)

            dn_plasma = -(4 * np.pi * e_electron**2 * N_ear)/(2 * m * (w0 * 1e15)**2)
            B_plasma[ti] = (2 * np.pi/wavelength * 1e9) * np.sum(dn_plasma * l_step * 1e9)

            P_plasma[ti] = -2 * np.pi * e_electron**2 / (m * (c * 1e6) * w0 *1e15) * np.sum(N_ear * l_step * 1e-9)
            P_integral.append(P_plasma[ti])
            N_ear = N_ear.tolist()
            AW3 = np.array(AW3)
            spectrum_plot.append(AW3)
            Spectrum_plot = np.array(np.abs(spectrum_plot))
            
            """
            \end{itemize}
            \item 计算傅里叶变换极限脉宽
            """
            AW_0 = np.abs(AW)/np.max(np.abs(AW))
            AW_3 = np.abs(AW3)/np.max(np.abs(AW3))
            AT_0 = np.abs(A)/np.max(np.abs(A))
            AT_3 = np.abs(AT3)/np.max(np.abs(AT3))
            c0 = 299792458
            lamda_interplot0 = lamda_interplot*1e-9
            lamda0 = lamda0 * 1e-9
            Ilamda = AW_3
            v = c0 / lamda_interplot0
            #v0 = c0 / lamda0
            Nv = len(v)
            v[0:Nv] = v[Nv-1::-1]
            Ilamda[0:Nv] = Ilamda[Nv-1::-1]
            dv = 1e10
            v1 = np.arange(v[0],v[-1],dv)
            Iv = np.interp(v1,v,Ilamda)

            """
            \begin{itemize}
            \item 增加时域分辨率
            \end{itemize}
            """
            N = 2**15 
            iv = np.zeros(N)
            Iv = np.concatenate((iv,Iv,iv))
            Ew = np.sqrt(Iv)
            num = len(Ew)
            t = np.linspace(-1/2/dv,1/2/dv-1/dv/num,num)
            t = t * 1e15
            Et = np.fft.fftshift(np.fft.fft(Ew))
            It = np.abs(Et)**2
            It = It/np.max(It)
            
            """
            \item 画图
            """
            plt.figure(figsize=(12,9),constrained_layout=True)

            """
            \begin{itemize}
            \item 绘制光谱图
            """
            plt.subplot(2,2,1)
            plt.plot(lamda_interplot,AW_0,'b',lamda_interplot,AW_3,'r')
            plt.xlabel('Wavelength (nm)')
            plt.ylabel('Amplitude')
            plt.title(f'spectrum of NO.{ti+1} pass')
            plt.legend(['Input spectrum','Output spectrum'],loc='upper left')
            _plt_FWHM2(lamda_interplot, AW_3, 'nm', scientific_notation=False, color='r')
            #_plt_FWHM2(lamda_interplot, AW_0, 'nm', scientific_notation=False, color='b')
            plt.xlim(1000, 1060)

            """
            \item 保存画图数据
            """
            D_plot = pd.DataFrame({'wavelength(nm)': lamda_interplot, 'Spectrum_Input': AW_0, 'Spectrum_Output': AW_3,'time(fs)': T, 'Pulse_Input': AT_0, 'Pulse_Output': AT_3})
            D_plot.to_excel(os.path.join('data\\mpc\\Data_plot\\', f'Plot_Data of NO{ti+1}.xlsx'), sheet_name='Sheet1', index=False)

            """
            \item 绘制时域脉冲
            """
            plt.subplot(2,2,2)
            ax1 = plt.gca()
            ax1.plot(T,AT_0,'k',T,AT_3,'r',t,It,'--b',linewidth = 1.5)
            ax1.set_xlabel('Time (fs)')
            ax1.set_ylabel('Amplitude')
            ax1.set_title(f'pulse shape of NO.{ti+1} pass')
            ax1.legend(['Input pulse','Output pulse','FTL pulse'],loc='upper left')
            #_plt_FWHM(t, It, 'fs', scientific_notation=False, color='b')
            _plt_FWHM(T, AT_0, 'fs', scientific_notation=False, color='b')
            ax1.set_xlim(-2e6, 2e6)

            ax2 = ax1.twinx()
            ax2.plot(T,dp,'g',linewidth = 1.5)
            ax2.set_ylabel('chirp',color='g')
            ax2.tick_params(axis='y', labelcolor='g')
            
            """
            \item FTL数据因为和其他光谱和脉冲数据长度不一致，所以单独保存
            """
            D_FTL = pd.DataFrame({'time(fs)': t, 'FTL_Pulse': It})
            D_FTL.to_excel(os.path.join('data\\mpc\\Data_plot\\FTL_Pulse\\', f'FTL of NO{ti+1}.xlsx'), sheet_name='Sheet1', index=False)
            

            """
            \item 绘制光谱等高线图
            """
            if ti > 0:
                plt.subplot(2,2,3)
                tim = np.arange(1,ti+2)
                X,Y = np.meshgrid(lamda_interplot,tim)
                contour = plt.contourf(X,Y,Spectrum_plot, 50 ,cmap='jet')
                plt.xlim(1000, 1060)
                plt.xlabel('Wavelength (nm)')
                plt.ylabel(f'NO.{ti+1} pass')
                plt.title('spectrum of light')
                plt.colorbar(contour)
                
            """
            \item 绘制B积分和P积分
            """
            plt.subplot(2,2,4)
            ax1 = plt.gca()
            ax1.plot(range(1,ti+2),B_integral,'b-o')
            ax1.set_xlabel(f'NO.{ti+1} pass')
            ax1.set_ylabel('B integral',color='b')
            ax1.tick_params(axis='y', labelcolor='b')

            ax2 = ax1.twinx()
            ax2.plot(range(1,ti+2),P_integral,'r-o')
            ax2.set_ylabel('P integral',color='r')
            ax2.tick_params(axis='y', labelcolor='r')
            plt.title('B and P integral')
            formatter = ScalarFormatter(useMathText=True)
            formatter.format = '%.2e'
            ax1.yaxis.set_major_formatter(formatter)

            """
            \item 保存图片
            """
            f = os.path.join('data\\mpc\\Plot_Output\\', f'mpc_pass{ti+1}.png')
            plt.savefig(f)
            plt.close()
            FWHM, r1, r2=_find_FWHM2(t, It)
            #FWHM=np.log10(FWHM/t0)
            FWHM1.append(FWHM)
            plt.plot(range(1,ti+2), FWHM1, 'b-o')
            plt.xlabel('Number of pass')
            plt.ylabel('FWHM (fs)')
            plt.title('FWHM of FTL pulse')
            f = os.path.join('data\\mpc\\Plot_Output\\FTL_pass\\', f'FWHM_pass{ti+1}.png')
            plt.savefig(f)
            plt.close()
            dp_FTL=pd.DataFrame({'number of pass': range(1,ti+2), 'FTL_Pulse': FWHM1})
            dp_FTL.to_excel(os.path.join('data\\mpc\\Data_plot\\FTL_Pass\\',f'FTL_pass{ti+1}.xlsx'), sheet_name='Sheet1', index=False)

            """
            \end{itemize}
            """

        """
        \end{enumerate}
        """

"""
\end{document}
"""           










