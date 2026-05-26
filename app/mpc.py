"""
Environment requirements: os, numpy, matplotlib, pandas
"""

"""Part I: Sequence Control"""

control = [
'multipass_cell',
]

"""Part II: Parameter Setting"""

setting = {
    
#'腔参数输入'
'mpc_length (mm)': 5000,
'radius_curvature (mm)': 1,
'number_of_passes': 1,
'gas_type': 'Ar', #air, He, Ne, Ar, Kr
'pressure_gas (bar)': 0.2,

#'光学参数输入'
'pulse_shape': 'gaussian', #gaussian, parabola,linear,chirp
'center_wavelength (nm)': 800,
'initial_pulse (fs)': 30,
'average_power (w)': 15,
'repeat_frequency (Hz)': 1000,

}

"""Part III: Run Pipe"""
from pipe._250823_mpc_linear_chirp import Pipe
for func in control: getattr(Pipe(setting), func)()
