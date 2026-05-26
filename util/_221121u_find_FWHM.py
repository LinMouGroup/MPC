"""
\documentclass[UTF8]{ctexart}
\pagestyle{plain}
\title{\_221121u\_find\_FWHM.py documentation}
\author{
林华 \\
linhua@opt.ac.cn
}
\date{2022-11-21}
\begin{document}
\ctexset{section/format=\Large\fangsong}
\ctexset{subsection/format=\large\fangsong}
\fangsong
\maketitle

\textbf{目标}:
构建实用工具辅助函数以查找大多数脉冲形状的\textbf{\textit{FWHM}}。

\section{导入包和辅助函数}
"""
import numpy as np
from scipy.interpolate import UnivariateSpline

"""
\section{定义辅助函数: \textbf{\textit{\_find\_FWHM()}}}
"""
def _find_FWHM(x, y):

    """
    \begin{itemize}
    \item 给出x\_ndarray和y\_ndarray,
   返回(FWHM, x1, x2), 其中x1和x2是最大值的一半处的坐标
    \end{itemize}
    """
    
    spline = UnivariateSpline(x, y - 0.5*y.max(), s=0)
    roots = spline.roots()
 
    left_roots = roots[roots<roots.mean()]
    right_roots = roots[roots>roots.mean()]
    r1 = left_roots.mean()
    r2 = right_roots.mean()
    FWHM = np.abs(r1 - r2)

    return FWHM, r1, r2

def _find_FWHM2(x, y):
     
     spline = UnivariateSpline(x, y - 0.5*y.max(), s=0)
     roots = spline.roots()
     r1 = np.min(roots)
     r2 = np.max(roots)
     FWHM = np.abs(r1 - r2)
     return FWHM, r1, r2
"""
光谱10dB带宽
"""
def _find_FWHM3(x, y):
     
     spline = UnivariateSpline(x, y - 0.1*y.max(), s=0)
     roots = spline.roots()
     r1 = np.min(roots)
     r2 = np.max(roots)
     FWHM = np.abs(r1 - r2)
     return FWHM, r1, r2
"""
\end{document}
"""
