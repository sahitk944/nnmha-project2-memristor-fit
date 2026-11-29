""" 
data_tools.py : This module contains functions for loading and processing I-V data, 
                    power exponent gamma and plotting for the measurement data 
    
"""
import re
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
import pandas as pd
import os
from scipy.signal import savgol_filter, find_peaks

###### ------------------- loading files and parsing them into return variables to use dowstream for power exponentand plotting ------------------- #########

def load_data(path): 
    """ 
    I will add these comments later."""

    header = None
    with open(path) as f: 
        for line in f:
            c = line.split('#')[0].strip()
            if c:
                header = 'infer' if re.search(r'[A-DF-Za-df-z]', line) else None
                break
    
    data_file = pd.read_csv(path, sep = None, engine = 'python', comment = '#', decimal = '.', header = header)

    if data_file.shape[1] < 2: 
        raise ValueError(f'{path} has only {data_file.shape[1]} column/s expected atleast 3')
    bad = []
    for c in data_file.columns:
        if not pd.api.types.is_numeric_dtype(data_file[c]):
            bad.append(c)
    if bad:
        raise ValueError(f'{path} not all columns are numeric')
    
    return data_file


def load_iv(path, cols = (0,1,2), scale = 1.0):
    ### I will add the comments later
    
    data_file = load_data(path)

    #cols = tuple(find_column(df,k) for k in 'time')
    if data_file.shape[1] != 3:
        raise ValueError(f'{path} expected to have 3 columns but had only {data_file.shape[1]}')
    
    t, V, I = (data_file[c].to_numpy(float) for c in data_file.columns)
    
    return t , V, I*scale

def load_pulse(path, scale = 1.0):
    data_file = load_data(path)

    return data_file.iloc[:,0], data_file.iloc[:, 1] * 1.0

######### ------------ power_exponent (gamma)  --------------- #############

def power_exponent(t, V, I, vmin = 0.05, win=31, rate_frac = 0.3, imin = 1e-9):
    """ Comments will be added later"""
    
    Is = savgol_filter(I, win, 3) if len(I) > win else I  # savgol_filter slides a window of polynomial function and then takes the center of that fit
    dV, dI = np.gradient(V,t) , np.gradient(Is,t)

    ### Three guards on which the power exponent gamma could fail and give larger noise
    ok = (np.abs(V) > vmin) & (np.abs(dV) > rate_frac * np.max(np.abs(dV))) & (np.abs(Is) > imin)

    # 4th guard regarding the how smoothness could mislead
    is_turn = np.where(np.diff(np.sign(dV)) != 0)[0]
    for k in is_turn:
        ok[max(0, k - win // 2 - 2) : k + win//2 +3] = False
    
    gamma = np.full(V.shape, np.nan)
    gamma[ok] = (dI[ok] / dV[ok]) * (V[ok]/Is[ok])

    return gamma


######## ----------------- helper function for loop coloring ------------ ############

def cycle_index(V, noise_frac = 0.01, min_cluster_gap = 0.1):

    ### Step 1: lets get all the troughs in the design, we are tackling this by inverting the signal and finding the peaks in that 

    span = V.max() - V.min()
    trough_pos, _ = find_peaks(-V, prominence= noise_frac*span) ## gives the position of the trough in V array
    if len(trough_pos) == 0:
        return np.zeros(len(V) , dtype= int)
    
    ### Step 2: 
    trough_values = V[trough_pos]
    rest_group, deep_group = trough_values[trough_values>0] , trough_values[trough_values<0]
    if len(rest_group) == 0 or len(deep_group) == 0:
        keep = trough_pos
    else: 
        rest,deep = np.median(rest_group) , np.median(deep_group)
        if(abs(rest - deep) < min_cluster_gap * span):
            keep = trough_pos       ## if some noise distorts and there are no deep cluster
        else:
            ## which troughs are boundaries by masking to get only the true values of the comparison insidde 
            keep = trough_pos[np.abs(trough_values - rest) < np.abs(trough_values - deep)]
        
    flag_arr = np.zeros(len(V), dtype=bool)
    flag_arr[keep[keep +1 < len(V)]+1] = True   # assigning True for the position just after the trough position(keep)
    cycle_flag = np.cumsum(flag_arr)            # cumulating function that gives the array as 0,0,0,1,1,1,1,2,2,2... for the flags that we got in the previous step

    cycle_size = np.bincount(cycle_flag)
    if len(cycle_size) > 1 and cycle_size[-1] < 0.2*np.median(cycle_size[:-1]):
        cycle_flag[cycle_flag == cycle_flag.max()] = cycle_flag.max() - 1
    
    return cycle_flag

##### ----------------------- helper function for arrows -----------------------

def _arrows(ax, x, y, color, placed, vmin= 0.4, min_sep = 0.045):
    to_axes = lambda xi, yi: ax.transAxes.inverted().transform(ax.transData.transform((xi, yi)))
    turn_points = np.where(np.diff(np.sign(np.diff(x))) !=0)[0]
    
    for seg in np.split(np.arange(len(x)), turn_points):
        if len(seg) < 40 or np.max(np.abs(x[seg])) < vmin:
            continue
        
        mid = np.argmin(np.abs(np.abs(x[seg]) - 0.5 * np.max(np.abs(x[seg]))))  # default spot at the middle of the curve 
        best,best_gap = mid, -1

        for i in sorted(range(10,len(seg) - 10), key = lambda i: abs(i-mid)):  # ordering the points in such a way that they are nearest first to the mid
            p = to_axes(x[seg[i]], y[seg[i]])
            gap = min((np.hypot(*(p-q)) for q in placed ), default = np.inf) # distance to nearest arrow

            if gap > best_gap :
                best, best_gap, best_p = i, gap, p
            if gap < min_sep:
                break
        
        placed.append(p)
        k = seg[best]
        k2 = min(k + max(3 ,len(seg)// 30), seg[-1])

        if k2 > k:
            ax.annotate('', xy=(x[k2], y[k2]), xytext = (x[k], y[k]), arrowprops = dict(arrowstyle = '-|>', color = color, lw = 1.3, mutation_scale = 14))


def plot_iv(t, V, I, title = 'IV_data', fname = None, model = None):
    """ Task 3: gull-wing plot (|I| on a log axis) with one color per loop arrows in time direction 
        plus V(t) and |I(t)| in the same corresponding colors"""
    t, V, I = (np.asarray(a, dtype=float) for a in (t, V, I))
    cyc = cycle_index(V)
    cmap = plt.get_cmap('viridis')
    n = cyc.max() + 1
    fig , (a1,a2,a3) = plt.subplots(1,3, figsize= (15, 4.4))

    for c in range(n):
        m = cyc == c
        col = cmap(c / max(n-1,1))
        a1.semilogy(V[m], np.abs(I[m]), color = col, lw = 1.3, label = f'loop {c+1}')
        a2.plot(t[m], V[m], color = col, lw = 1.3)
        a3.semilogy(t[m], np.abs(I[m]), color = col, lw = 1.3)
    
    if model is not None:
        tm, Vm, Im = model
        a1.semilogy(Vm, np.abs(Im), 'k---', lw =1, label = 'model')
        a3.semilogy(tm, np.abs(Im), 'k---', lw =1)
    
    a1.relim(); a1.autoscale_view()
    placed=[]
    for c in range(n):
        m = cyc == c
        _arrows(a1, V[m], np.abs(I[m]), cmap(c/max(n-1,1)), placed)
    
    a1.set(xlabel='V (V)', ylabel='|I| (A)', title=title + ': gull-wing (arrows = time direction)')
    a2.set(xlabel='time (s)', ylabel='V (V)', title='voltage over time')
    a3.set(xlabel='time (s)', ylabel='|I| (A)', title='current over time')

    a1.legend(fontsize = 7, ncol =2)
    for a in (a1, a2, a3):
        a.grid(alpha = 0.3)
    fig.tight_layout()
    if fname:
        fig.savefig(fname, dpi = 130)
    return fig


def plot_gamma(t, V, I, fname = None, extra = None, frozen = None):
    """Task 3 (second part): power exponent gamma vs sqrt(|V|) """

    fig, ax = plt.subplots(figsize = (6.4, 4.6))
    series = [('data' , t, V, I)] + (extra or [])

    for k, (lab, tt, VV, II) in enumerate(series):
        g = power_exponent(tt, VV, II)
        pos = VV > 0
        ax.plot(np.sqrt(np.abs(VV[pos])), g[pos], '.', ms =3, color = f'C{k}', label = f'{lab}, V>0' )
        ax.plot(np.sqrt(np.abs(VV[~pos])), g[~pos], 'x', ms =3, color = 'red', alpha = .5, label = f'{lab}, V<0')
    
    """ should add frozen"""
    for val,name in ((1, 'ohmic 1'), (1.5, 'Child 1.5'), (2, 'SCLC 2')):
        ax.axhline(val, color = 'gray', lw = 0.8, ls = ':')
        ax.text(0.02, val+0.05, name, color = 'gray', fontsize = 8)
    
    xs = np.linspace(0, 1.8, 50)
    ax.plot(xs, 1 + 2.0 * xs, color='gray', lw=0.8, ls='--')
    ax.text(0.05, 2.6, 'PF : 1 + k sqrt(V)', color = 'gray', fontsize = 8, rotation = 0)
    ax.set(xlabel = r'$\sqrt{|V|}$ (V$^{1/2}$', ylabel = r'$\gamma = d\ln I/d\ln V$', ylim = (-2, 8), title = 'Power exponent (Acha 2017 representation)')
    ax.legend(fontsize = 7)
    ax.grid(alpha = 0.3)
    fig.tight_layout()
    if fname:
        fig.savefig(fname, dpi = 130)
    
    return fig






