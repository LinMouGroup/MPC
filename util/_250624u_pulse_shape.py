"""
\documentclass[UTF8]{ctexart}
\pagestyle{plain}
\title{\_250410u\_air\_type.py documentation}
\author{
唐琦\\
tangqi2023@opt.ac.cn
}
\date{2025-4-10}
\begin{document}
\ctexset{section/format=\Large\fangsong}
\ctexset{subsection/format=\large\fangsong}
\fangsong
\maketitle

\textbf{目标}:
根据app.mpc中的'gas_type'选择对应的气体参数。

\section{导入包和辅助函数}
"""
import numpy as np
import sympy as sp

def _get_pulse_shape(pulse_shape,T,t0,L,s,u):
    """
    \begin{itemize}
    \item 获取脉冲类型
    \end{itemize}
    """
    if pulse_shape == 'gaussian':
       A = np.exp(-4*np.log(2)*(T/t0)**2)
       #A = np.sqrt(A)
       C=1
    elif pulse_shape == 'chirp_line4':
       z=0.1
       GVD = 3.15e10
       A = t0/np.sqrt(t0**2-1j*GVD*z)*np.exp(-T**2/2/(t0**2-1j*GVD*z))
       A = np.abs(A)**2
       A = A/np.max(A)
       C=1
    elif pulse_shape == 'parabola':
       Ai = 1-3*(T/t0)**2
       Ai[Ai<0] = 0
       A = np.sqrt(Ai)
       C=1
    elif pulse_shape == 'linear':
       C0 = 3*np.sqrt(3)*u/4/t0
       C = -9*u*np.sqrt(3)/2/t0**3
       Ai = 1/2*C*T**2+C0
       Ai=np.array(Ai,dtype=np.float64)
       Ai[Ai<0] = 0
       Ai = Ai/np.max(Ai)
       A = np.sqrt(Ai)
    elif pulse_shape == 'chirp':
       zz=L
       C0 = 3*u/2/1.414/t0
       C = -4*C0/t0**2#模方
       #C0 = 3*np.sqrt(3)*u/4/t0模
       #C = -9*u*np.sqrt(3)/2/t0**3
       Ai = (1-2*C*s*zz*T-np.sqrt(1-4*C*s*T*zz-8*C0*C*s**2*zz**2))/(4*C*s**2*zz**2)#C0+1/2*C*T**2+C**2*s*zz*T**3
       dis = 1-4*C*s*T*zz-8*C0*C*s**2*zz**2
       Ai = np.where(dis >=0,(1-2*C*s*zz*T-np.sqrt(1-4*C*s*T*zz-8*C0*C*s**2*zz**2))/(4*C*s**2*zz**2),0)
       Ai[Ai<0]= 0
       Ai=np.array(Ai,dtype=np.float64)
       Ai = Ai/np.max(Ai)
       
      #  Ai = C0+1/2*C*T**2+C**2*s*zz*T**3
      #  Ai=np.array(Ai,dtype=np.float64)
      #  co = [C**2*s*zz,1/2*C,0,C0]
      #  ro = np.roots(co)
      #  ro.sort()
      #  Ai = np.where((T>=ro[0])&(T<=ro[1]),Ai,0)
       
       A = np.sqrt(Ai)
    else:
       print('Error: pulse_shape is not supported.')
       return None
    
    return A,C