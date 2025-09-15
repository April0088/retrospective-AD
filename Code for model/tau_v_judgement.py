import numpy as np
import matplotlib.pylab as plt
import sys
from matplotlib.ticker import LinearLocator, ScalarFormatter
import os

sys.path.append('../../')
import CANN_mod.CANN_1D.CANN_1D as CANN
import useful_functions as uf

from scipy import signal
import scipy
import matplotlib as mt

font = 20
numfont = 20
mt.rcParams['pdf.fonttype'] = 42
maxm_const = 1
sigma_const = 200

figure_path = './negative_tauv_judgement_cellschange/k/'
os.makedirs(figure_path, exist_ok=True)
num = 10
# sigma = np.linspace(4.98, 5, num)
sigma = np.linspace(10, 210, num)
bi_uni = np.zeros(num)

for numi in range(num):
    sigmai = sigma[numi]

    N = 512
    mbar = 150.8  # bimodal150 #unimodal151.2
    var_m = 0.12  # 0.12
    vbar = 0.5  # 0.4
    J0 = 1
    k0 = 5
    J0 = J0 / N * 512
    a = 0.4
    tau = 3  # 1
    tau_v = 144  # 48
    dt = tau / 10
    m = mbar * tau / tau_v
    # kc=(1+tau/tau_v)*(1+2*m-tau/tau_v)*density*J0^2/(32*np.pi*a^2*(1+m)^4)
    k_ini = k0 / N * 512
    A = np.sqrt(2 * np.pi * a ** 2)
    alpha = 0.19
    v = a / tau_v * vbar
    T = 8 * np.pi / v


    placefield = 2.5 * a

    J = np.zeros(N)
    J0 = 1  # 1
    coordinatex = np.arange(-np.pi, np.pi, 2 * np.pi / N)
    delta_z_squre = (coordinatex) ** 2
    J = J0 / A * np.exp(-(delta_z_squre) / (2 * a ** 2))
    J = np.roll(J, shift=int(N / 2))
    # k = sigmai
    k = k_ini * np.exp(-delta_z_squre / (2 * sigmai ** 2))

    net = CANN.CANN_1D(N, k, m, J, tau, tau_v, True, maxm = maxm_const, sigma = sigma_const)

    I = np.zeros(N)

    U_profile = np.zeros([int(T / dt), N])
    Is = np.empty([int(T / dt), N], dtype=float)
    positions = np.empty(int(T / dt), dtype=float)
    times = np.empty(int(T / dt), dtype=float)

    start = 0

    for t in range(int(T / dt)):
        z = start + v * t * dt
        z = z % (2 * np.pi) - np.pi + start
        delta_z = coordinatex - z
        index = np.pi < abs(delta_z)
        delta_z[index] = 2 * np.pi - abs(delta_z[index])
        I_ext = alpha * np.exp(-(delta_z) ** 2 / (4 * a ** 2))
        net.update(I_ext, dt)
        U_profile[t] = net.U_bump
        Is[t] = I_ext
        positions[t] = z
        times[t] = t * dt

    U_profile = U_profile[int(T / dt / 2):]
    positions = positions[int(T / dt / 2):]
    T = T / 2

    decoded_position = uf.complex_arg((U_profile * np.exp(1j * coordinatex)).sum(1) / U_profile.sum(1))  # (relative_loc*coordinate).sum(1)/relative_loc.sum(1) -positions
    decoded_position = np.arcsin(np.sin((decoded_position.T - positions).T))

    '''plt.figure()
    plt.plot(U_profile)'''

    smoothed_decoded_position = scipy.ndimage.filters.gaussian_filter(decoded_position, sigma=5)

    # plt.figure()
    # p2 = plt.plot(smoothed_decoded_position)
    # plt.legend(['gaussian'])


    # peaks
    valleys = uf.find_valleys(smoothed_decoded_position)
    begin = valleys[2]
    if len(valleys) % 2 == 1:
        end = valleys[-1]
    else:
        end = valleys[-2]
    smoothed_decoded_position = smoothed_decoded_position[begin:end]
    U_profile = U_profile[begin:end]

    positions = positions[begin:end]
    # print(positions.shape)
    times = times[begin:end]
    peaks = uf.find_peaks(smoothed_decoded_position)
    # print(len(valleys))
    valleys = uf.find_valleys(smoothed_decoded_position)
    # print(len(valleys))
    valleys = np.hstack([np.array([0]), valleys])
    valleys = np.hstack([valleys, times.shape[0]])

    phases = []

    for i in range(1, valleys.shape[0], 1):
        l = valleys[i] - valleys[i - 1]
        for j in range(l):
            phase = uf.my_round(j / l * 360)  # 720)
            phases.append(phase)
    phases = np.array(phases)
    # print(valleys[-1],'phase',phases.shape)

    phase_pos = np.zeros([721, int(2 * placefield / (2 * np.pi / N)) + 1])

    cell_types = -np.ones(N)

    phases_uni = np.zeros(721)
    phases_bi = np.zeros(721)
    for index in range(N):
        activity = U_profile[:, index]
        phases_i = np.zeros(721)
        phases_i_raw = np.zeros(721)
        for time in range(activity.shape[0]):
            phase = phases[time]
            phases_i_raw[int(phase / 0.5)] += activity[time]

        phases_i = scipy.ndimage.filters.gaussian_filter(phases_i_raw, sigma=14)

        phases_i /= phases_i.max()
        phases_i -=  phases_i.min()

        # peaks
        peaks = uf.find_peaks(phases_i)
        peaks = np.array(peaks)

        if len(peaks) == 0:
            num_peaks_p = 0
        else:
            wid, _, _, _ = signal.peak_widths(phases_i, peaks)
            p, _, _ = signal.peak_prominences(phases_i, peaks)
            act = phases_i[peaks]
            xxx = np.where(wid > 60)[0]
            peaks = peaks[xxx]
            wid = wid[xxx]
            p = p[xxx]
            act = act[xxx]
            xxx = np.where(p > 0.05)[0]
            peaks = peaks[xxx]
            wid = wid[xxx]
            p = p[xxx]
            act = act[xxx]
            min_value = phases_i.min()
            xxx = np.where(act - min_value > 1 / 10 * (phases_i.max() - min_value))
            dis = np.diff(peaks)
            xxx = np.where(dis < 100)[0]
            invalid = []
            for i in xxx:
                if act[i] < act[i + 1]:
                    invalid.append(i)
                else:
                    invalid.append(i + 1)
            peaks = np.delete(peaks, invalid)
            wid = np.delete(wid, invalid)
            p = np.delete(p, invalid)
            act = np.delete(act, invalid)
            num_peaks_p = peaks.shape[0]

        # valleys counting number of peaks and valleys at the same time and accept the larger one
        peaks = uf.find_peaks(-phases_i)
        peaks = np.array(peaks)
        if (len(peaks) == 0):
            num_peaks_v = 0
        else:
            wid, _, _, _ = signal.peak_widths(-phases_i, peaks)
            p, _, _ = signal.peak_prominences(-phases_i, peaks)
            act = -phases_i[peaks]
            xxx = np.where(wid > 60)[0]
            peaks = peaks[xxx]
            wid = wid[xxx]
            p = p[xxx]
            act = act[xxx]
            xxx = np.where(p > 0.05)[0]
            peaks = peaks[xxx]
            wid = wid[xxx]
            p = p[xxx]
            act = act[xxx]
            min_value = (-phases_i).min()
            xxx = np.where(act - min_value > 1 / 10 * (-phases_i.max() - min_value))
            dis = np.diff(peaks)
            xxx = np.where(dis < 100)[0]
            invalid = []
            for i in xxx:
                if act[i] < act[i + 1]:
                    invalid.append(i)
                else:
                    invalid.append(i + 1)
            peaks = np.delete(peaks, invalid)
            wid = np.delete(wid, invalid)
            p = np.delete(p, invalid)
            act = np.delete(act, invalid)
            num_peaks_v = peaks.shape[0]

        num_peaks = max(num_peaks_p, num_peaks_v)
        if num_peaks == 1:
            a = 1

        '''plt.plot(phases_i)
        plt.title('num_peak={}'.format(num_peaks))
        plt.show()'''

        if num_peaks == 1:
            cell_types[index] = 0  # unimodal
            phases_uni += phases_i_raw
        elif num_peaks == 2:
            cell_types[index] = 1  # bimodal
            phases_bi += phases_i_raw
        else:
            continue

    unimodals = np.where(cell_types == 0)[0]
    bimodals = np.where(cell_types == 1)[0]
    num_uni = unimodals.shape[0]
    num_bi = bimodals.shape[0]

    print('unimodel:{} bimodal:{}'.format(num_uni, num_bi))
    bi_uni[numi] = num_bi - num_uni

np.savez(figure_path + 'sigma_bi_uni_data.npz', sigma=sigma, bi_uni=bi_uni)


def plot_and_save_percentage(x, y, xlabel, ylabel, x_decimal=2, filename=None,
                             figure_path='./figures_distribution/',
                             font=20, numfont=20, figsize=(8, 6), dpi=600):
    plt.figure(figsize=figsize, dpi=dpi)
    ax = plt.gca()
    plt.plot(x, y, marker='o', clip_on=False, color='k')

    ax.scatter(
        x[0], y[0],
        color='red',
        s=12 ** 2,
        clip_on=False,
        zorder=5
    )
    ax.scatter(
        x[-1], y[-1],
        color='blue',
        s=12 ** 2,
        clip_on=False,
        zorder=5
    )

    plt.xlabel(xlabel, fontsize=font)
    plt.ylabel(ylabel, fontsize=font)
    plt.tick_params(axis='both', which='major', labelsize=numfont)
    ax = plt.gca()

    # 先计算刻度
    x_ticks = np.linspace(x[0], x[-1], 5)
    # 然后计算刻度间隔
    tick_interval = (x[-1] - x[0]) / 8
    # 最后设置扩展后的显示范围
    xlim = (x[0] - tick_interval, x[-1] + tick_interval)

    ax.set_xlim(xlim)
    ax.set_ylim(0, 1)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_yticklabels(['0%', '25%', '50%', '75%', '100%'])

    ax.set_xticks(x_ticks)
    x_format = f"{{:.{x_decimal}f}}"
    xtick_labels = [x_format.format(pos) for pos in x_ticks]
    ax.set_xticklabels(xtick_labels)

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    if filename:
        plt.tight_layout()
        plt.savefig(os.path.join(figure_path, filename), bbox_inches='tight')
        eps_filename = os.path.splitext(filename)[0] + ".eps"
        plt.savefig(os.path.join(figure_path, eps_filename), format='eps', bbox_inches='tight', transparent=False,
                    facecolor='white')
        plt.close()

plot_and_save_percentage(sigma, (512 + bi_uni) / 1024, 'σ$_{k}$',
                        'bimodal cells ratio',
                        x_decimal=0, filename='krange-figure.png', figure_path=figure_path)