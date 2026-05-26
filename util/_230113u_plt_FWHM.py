"""
\documentclass[UTF8]{ctexart}
\pagestyle{plain}
\title{\_230113u\_plt\_FWHM.py documentation}
\author{
林华\\
linhua@opt.ac.cn
}
\date{2023-1-13}
\begin{document}
\ctexset{section/format=\Large\fangsong}
\ctexset{subsection/format=\large\fangsong}
\fangsong
\maketitle

\textbf{目标}:
用matplotlib ax中绘制FWHM。

\section{导入包和辅助函数}
"""
import numpy as np
import matplotlib.pyplot as plt
from util._221121u_find_FWHM import _find_FWHM
from util._221121u_find_FWHM import _find_FWHM2
from util._221121u_find_FWHM import _find_FWHM3

"""
\section{定义辅助函数: \textbf{\textit{\_plt\_FWHM()}}}
"""
def _plt_FWHM(t, I_t, unit,
    scientific_notation=True,
    color='darkorange',
    ):

    """
    \begin{itemize}
    \item 绘制脉冲半宽
    \end{itemize}
    """
    t1_fwhm, r1_I, r2_I = _find_FWHM(t, I_t)
    plt.plot([r1_I-t1_fwhm, r1_I], [0.5, 0.5], color=color)
    plt.plot([r2_I+t1_fwhm, r2_I], [0.5, 0.5], color=color)
    plt.plot(r1_I, 0.5, marker=5, color=color)
    plt.plot(r2_I, 0.5, marker=4, color=color)
    if scientific_notation:
        plt.text(r1_I, 0.75,
            "%.2e %s" % (r2_I-r1_I, unit),
            va='center')
    else:
        plt.text(r1_I, 0.75,
            "%.1f %s" % (r2_I-r1_I, unit),
            va='center')
    plt.xlim(r1_I-3*t1_fwhm, r2_I+3*t1_fwhm)

"""
MPC光谱国际单位专用
"""
def _plt_FWHM2(t, I_t, unit,
    scientific_notation=True,
    color='darkorange',
    ):

    """
    \begin{itemize}
    \item 绘制脉冲半宽
    \end{itemize}
    """
    t1_fwhm, r1_I, r2_I = _find_FWHM2(t, I_t)
    plt.plot([r1_I-t1_fwhm, r1_I], [0.5, 0.5], color=color)
    plt.plot([r2_I+t1_fwhm, r2_I], [0.5, 0.5], color=color)
    plt.plot(r1_I, 0.5, marker=5, color=color)
    plt.plot(r2_I, 0.5, marker=4, color=color)
    if scientific_notation:
        plt.text(r1_I, 0.5,
            "%.2e %s" % ((r2_I-r1_I), unit),
            va='center')
    else:
        plt.text(r1_I, 0.5,
            "%.1f %s" % ((r2_I-r1_I), unit),
            va='center')
    plt.xlim(r1_I-3*t1_fwhm, r2_I+3*t1_fwhm)
"""
MPC脉冲国际单位专用
"""
def _plt_FWHM3(t, I_t, unit,
    scientific_notation=True,
    color='darkorange',
    ):

    """
    \begin{itemize}
    \item 绘制脉冲半宽
    \end{itemize}
    """
    t1_fwhm, r1_I, r2_I = _find_FWHM2(t, I_t)
    plt.plot([r1_I-t1_fwhm, r1_I], [0.5, 0.5], color=color)
    plt.plot([r2_I+t1_fwhm, r2_I], [0.5, 0.5], color=color)
    plt.plot(r1_I, 0.5, marker=5, color=color)
    plt.plot(r2_I, 0.5, marker=4, color=color)
    if scientific_notation:
        plt.text(r2_I, 0.75,
            "%.2e %s" % ((r2_I-r1_I)*1e15, unit),
            va='center')
    else:
        plt.text(r1_I, 0.75,
            "%.1f %s" % ((r2_I-r1_I)*1e15, unit),
            va='center')
    plt.xlim(r1_I-3*t1_fwhm, r2_I+3*t1_fwhm)
"""
\end{document}
"""
