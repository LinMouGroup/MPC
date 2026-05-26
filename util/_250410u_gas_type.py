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
def _get_air_type(gas_type):
    """
    \begin{itemize}
    \item 获取气体类型
    \end{itemize}
    """
    if gas_type == 'air':
        n1 = 1.000293
        n2 = 8.5E-6 #nm2/w
        GVD = 1.0E-10
        TOD = 0
    elif gas_type == 'He':
        n1 = 1.000036
        n2 = 3.4E-6
        GVD = 1.0E-10
        TOD = 0
    elif gas_type == 'Ne':
        n1 = 1.000066
        n2 = 8.5E-6
        GVD = 1.0E-15
        TOD = 0
    elif gas_type == 'Ar':
        n1 = 1.000066
        n2 = 0.37e-20*1e-4
        GVD = -3.3005E-33
        TOD = 0#7.6925e-46
    elif gas_type == 'Kr': 
        n1 = 1.000066
        n2 = 2.7E-6
        GVD = 1.0E-10
        TOD = 0
    else:
        print('Error: gas_type is not supported.')
        return None
    
    return n1, n2, GVD, TOD