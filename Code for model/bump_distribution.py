import numpy as np
import matplotlib.pylab as plt
import matplotlib.animation as am
import sys
import seaborn as sns
import time
import heapq

sys.path.append('../../')
import CANN_mod.CANN_1D.CANN_1D as CANN
import useful_functions as uf

from scipy import signal
import scipy
import matplotlib as mt
from scipy.ndimage import gaussian_filter
import matplotlib.gridspec as gs

import os


def adjust_y_limits(data, n_ticks=9):
    data_min, data_max = min(data), max(data)
    data_range = data_max - data_min

    margin = data_range * 0.1
    y_min = data_min - margin
    y_max = data_max + margin

    step = (y_max - y_min) / ((n_ticks - 1) / 2)

    magnitude = 10 ** np.floor(np.log10(step))
    if step / magnitude < 1:
        nice_step = magnitude / 2
    elif step / magnitude < 2:
        nice_step = magnitude
    elif step / magnitude < 5:
        nice_step = 2.5 * magnitude
    elif step / magnitude < 10:
        nice_step = 5 * magnitude
    else:
        nice_step = 10 * magnitude

    if magnitude >= 100:
        nice_step = 128
        nice_min = -512
        nice_max = 512
        return nice_min, nice_max, nice_step

    nice_min = np.floor(y_min / nice_step) * nice_step
    nice_max = nice_min + nice_step * (n_ticks - 1)

    if n_ticks == 9:
        nice_min_little, nice_max_little, step_little = adjust_y_limits(data, n_ticks - 2)
        period_little = nice_max_little - nice_min_little
        period = nice_max - nice_min
        if period > period_little:
            return nice_min_little, nice_max_little, step_little

    return nice_min, nice_max, nice_step


def plot_and_save(x, y, xlabel, ylabel, x_decimal=0, y_decimal=2, filename=None,
                  use_adjust_limits=True, figure_path='./figures_distribution/',
                  font=20, numfont=20, figsize=(8, 6), dpi=600):
    plt.figure(figsize=figsize, dpi=dpi)
    plt.plot(x, y, marker='o', clip_on=False, color='k')
    plt.xlabel(xlabel, fontsize=font)
    plt.ylabel(ylabel, fontsize=font)
    plt.tick_params(axis='both', which='major', labelsize=numfont)
    ax = plt.gca()
    ax.scatter(
        x[0], y[0],
        color='blue',
        s=12 ** 2,
        clip_on=False,
        zorder=5
    )
    ax.scatter(
        x[15], y[15],
        color='purple',
        s=12 ** 2,
        clip_on=False,
        zorder=5
    )
    ax.scatter(
        x[-1], y[-1],
        color='red',
        s=12 ** 2,
        clip_on=False,
        zorder=5
    )

    xlim = (x[0], x[-1])
    ax.set_xlim(xlim)

    if use_adjust_limits:
        y_min, y_max, y_step = adjust_y_limits(y)
        ax.set_ylim(y_min, y_max)

        x_ticks = np.linspace(xlim[0], xlim[1], 9)
        y_ticks = np.arange(y_min, y_max + y_step / 2, y_step)
        ax.set_xticks(x_ticks)
        ax.set_yticks(y_ticks)

        x_format = f"{{:.{x_decimal}f}}"
        y_format = f"{{:.{y_decimal}f}}"
        xtick_labels = [x_format.format(pos) if i % 2 == 0 else "" for i, pos in enumerate(x_ticks)]
        ytick_labels = [("0" if abs(pos) < 1e-10 else y_format.format(pos)) if i % 2 == 0 else "" for i, pos in
                        enumerate(y_ticks)]
    else:
        ax.xaxis.set_major_locator(plt.MaxNLocator(nbins=9))
        ax.yaxis.set_major_locator(plt.MaxNLocator(nbins=9))
        xtick_positions = ax.get_xticks()
        ytick_positions = ax.get_yticks()
        xtick_labels = [f"{pos:g}" if i % 2 == 0 else "" for i, pos in enumerate(xtick_positions)]
        ytick_labels = [("0" if abs(pos) < 1e-10 else f"{pos:g}") if i % 2 == 0 else "" for i, pos in
                        enumerate(ytick_positions)]
        ax.set_xticks(xtick_positions)
        ax.set_yticks(ytick_positions)

    ax.set_xticklabels(xtick_labels)
    ax.set_yticklabels(ytick_labels)

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    if filename:
        plt.tight_layout()
        plt.savefig(os.path.join(figure_path, filename), bbox_inches='tight')
        eps_filename = os.path.splitext(filename)[0] + ".eps"
        plt.savefig(os.path.join(figure_path, eps_filename), format='eps', bbox_inches='tight', transparent=False,
                    facecolor='white')
        plt.close()


def plot_and_save_percentage(x, y, xlabel, ylabel, x_decimal=0, filename=None,
                             figure_path='./figures_distribution/',
                             font=20, numfont=20, figsize=(8, 6), dpi=600):
    plt.figure(figsize=figsize, dpi=dpi)
    ax = plt.gca()
    plt.plot(x, y, marker='o', clip_on=False, color='k')

    ax.scatter(
        x[0], y[0],
        color='blue',
        s=8 ** 2,
        clip_on=False,
        zorder=5
    )
    ax.scatter(
        x[-1], y[-1],
        color='red',
        s=8 ** 2,
        clip_on=False,
        zorder=5
    )

    plt.xlabel(xlabel, fontsize=font)
    plt.ylabel(ylabel, fontsize=font)
    plt.tick_params(axis='both', which='major', labelsize=numfont)
    ax = plt.gca()

    xlim = (x[0], x[-1])
    ax.set_xlim(xlim)
    ax.set_ylim(0, 1)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_yticklabels(['0%', '25%', '50%', '75%', '100%'])

    x_ticks = np.linspace(xlim[0], xlim[1], 9)
    ax.set_xticks(x_ticks)
    x_format = f"{{:.{x_decimal}f}}"
    xtick_labels = [x_format.format(pos) if i % 2 == 0 else "" for i, pos in enumerate(x_ticks)]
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

font = 20
numfont = 20
mt.rcParams['pdf.fonttype'] = 42
maxm_const = 1
sigma_const = 200

figure_path = './figures_distribution/m/'

def calc_distribution_feature(distribution):
    mean_feature = np.mean(distribution)
    variance_feature = np.std(distribution)
    variable_coefficient = scipy.stats.tstd(distribution) / scipy.stats.tmean(distribution)
    skewness = scipy.stats.skew(distribution)
    kurtosis = scipy.stats.kurtosis(distribution)
    return mean_feature, variance_feature, variable_coefficient, skewness, kurtosis

# num = 30
# sigma = np.linspace(0, 4, num)
# mean = np.zeros(num)
# var = np.zeros(num)
# variable = np.zeros(num)
# skew = np.zeros(num)
# kur = np.zeros(num)
#
# for numi in range(num):
#     sigmai = sigma[numi]
#
#     N = 512
#     mbar = 150.8  # bimodal150 #unimodal151.2
#     var_m = 0.12  # 0.12
#     vbar = 0.5  # 0.4
#     J0 = 1
#     k0 = 5
#     J0 = J0 / N * 512
#     a = 0.4
#     tau = 3  # 1
#     tau_v = 144  # 48
#     dt = tau / 10
#     # kc=(1+tau/tau_v)*(1+2*m-tau/tau_v)*density*J0^2/(32*np.pi*a^2*(1+m)^4)
#     k = k0 / N * 512
#     A = np.sqrt(2 * np.pi * a ** 2)
#     alpha = 0.19
#     v = a / tau_v * vbar
#     T = 8 * np.pi / v
#
#
#     placefield = 2.5 * a
#
#     J = np.zeros(N)
#     J0 = 1  # 1
#     coordinatex = np.arange(-np.pi, np.pi, 2 * np.pi / N)
#     delta_z_squre = (coordinatex) ** 2
#     J = J0 / A * np.exp(-(delta_z_squre) / (2 * a ** 2))
#     J = np.roll(J, shift=int(N / 2))
#     np.random.seed(int(time.time() * 10 ** 7) % 2 ** 32)
#     m = (mbar + sigmai * np.random.normal(0, 1, N)) * tau / tau_v
#
#     net = CANN.CANN_1D(N, k, m, J, tau, tau_v, True)
#
#     I = np.zeros(N)
#
#     U_profile = np.zeros([int(T / dt), N])
#     Is = np.empty([int(T / dt), N], dtype=float)
#     positions = np.empty(int(T / dt), dtype=float)
#     times = np.empty(int(T / dt), dtype=float)
#
#     start = 0
#
#     for t in range(int(T / dt)):
#         z = start + v * t * dt
#         z = z % (2 * np.pi) - np.pi + start
#         delta_z = coordinatex - z
#         index = np.pi < abs(delta_z)
#         delta_z[index] = 2 * np.pi - abs(delta_z[index])
#         I_ext = alpha * np.exp(-(delta_z) ** 2 / (4 * a ** 2))
#         net.update(I_ext, dt)
#         U_profile[t] = net.U_bump
#         Is[t] = I_ext
#         positions[t] = z
#         times[t] = t * dt
#
#     U_profile = U_profile[int(T / dt / 2):]
#     positions = positions[int(T / dt / 2):]
#     T = T / 2
#
#     decoded_position = uf.complex_arg((U_profile * np.exp(1j * coordinatex)).sum(1) / U_profile.sum(1))  # (relative_loc*coordinate).sum(1)/relative_loc.sum(1) -positions
#     decoded_position = np.arcsin(np.sin((decoded_position.T - positions).T))
#
#     '''plt.figure()
#     plt.plot(U_profile)'''
#
#     smoothed_decoded_position = gaussian_filter(decoded_position, sigma=5)
#
#     # plt.figure()
#     # p2 = plt.plot(smoothed_decoded_position)
#     # plt.legend(['gaussian'])
#
#
#     # peaks
#     valleys = uf.find_valleys(smoothed_decoded_position)
#     begin = valleys[2]
#     if len(valleys) % 2 == 1:
#         end = valleys[-1]
#     else:
#         end = valleys[-2]
#     smoothed_decoded_position = smoothed_decoded_position[begin:end]
#     U_profile = U_profile[begin:end]
#
#     positions = positions[begin:end]
#     # print(positions.shape)
#     times = times[begin:end]
#     peaks = uf.find_peaks(smoothed_decoded_position)
#     # print(len(valleys))
#     valleys = uf.find_valleys(smoothed_decoded_position)
#     # print(len(valleys))
#     valleys = np.hstack([np.array([0]), valleys])
#     valleys = np.hstack([valleys, times.shape[0]])
#
#     phases = []
#
#     for i in range(1, valleys.shape[0], 1):
#         l = valleys[i] - valleys[i - 1]
#         for j in range(l):
#             phase = uf.my_round(j / l * 360)  # 720)
#             phases.append(phase)
#     phases = np.array(phases)
#     # print(valleys[-1],'phase',phases.shape)
#
#     phase_pos = np.zeros([721, int(2 * placefield / (2 * np.pi / N)) + 1])
#
#     cell_types = -np.ones(N)
#     delta_distribution = np.zeros(N)
#
#     for index in range(N):
#         activity = U_profile[:, index]
#         phases_i = np.zeros(721)
#         for tm in range(activity.shape[0]):
#             phase = phases[tm]
#             phases_i[int(phase / 0.5)] += activity[tm]
#
#         phases_extended = np.concatenate([phases_i, phases_i, phases_i])
#         phases_i = gaussian_filter(phases_extended, sigma=14)
#         phases_i = phases_i[721:1442]
#
#         phases_i /= phases_i.max()
#         phases_i -= phases_i.min()
#
#         # peaks
#         peaks = uf.find_peaks(phases_i)
#         peaks = np.array(peaks)
#
#         if len(peaks) == 0:
#             num_peaks_p = 0
#         else:
#             wid, _, _, _ = signal.peak_widths(phases_i, peaks)
#             p, _, _ = signal.peak_prominences(phases_i, peaks)
#             act = phases_i[peaks]
#             xxx = np.where(wid > 60)[0]
#             peaks = peaks[xxx]
#             wid = wid[xxx]
#             p = p[xxx]
#             act = act[xxx]
#             xxx = np.where(p > 0.05)[0]
#             peaks = peaks[xxx]
#             wid = wid[xxx]
#             p = p[xxx]
#             act = act[xxx]
#             min_value = phases_i.min()
#             xxx = np.where(act - min_value > 1 / 10 * (phases_i.max() - min_value))
#             dis = np.diff(peaks)
#             xxx = np.where(dis < 100)[0]
#             invalid = []
#             for i in xxx:
#                 if act[i] < act[i + 1]:
#                     invalid.append(i)
#                 else:
#                     invalid.append(i + 1)
#             peaks = np.delete(peaks, invalid)
#             wid = np.delete(wid, invalid)
#             p = np.delete(p, invalid)
#             act = np.delete(act, invalid)
#             num_peaks_p = peaks.shape[0]
#
#         valley = uf.find_peaks(-phases_i)
#         valley = np.array(valley)
#         if (len(valley) == 0):
#             num_peaks_v = 0
#         else:
#             wid, _, _, _ = signal.peak_widths(-phases_i, valley)
#             p, _, _ = signal.peak_prominences(-phases_i, valley)
#             act = -phases_i[valley]
#             xxx = np.where(wid > 60)[0]
#             valley = valley[xxx]
#             wid = wid[xxx]
#             p = p[xxx]
#             act = act[xxx]
#             xxx = np.where(p > 0.05)[0]
#             valley = valley[xxx]
#             wid = wid[xxx]
#             p = p[xxx]
#             act = act[xxx]
#             min_value = (-phases_i).min()
#             xxx = np.where(act - min_value > 1 / 10 * (-phases_i.max() - min_value))
#             dis = np.diff(valley)
#             xxx = np.where(dis < 100)[0]
#             invalid = []
#             for i in xxx:
#                 if act[i] < act[i + 1]:
#                     invalid.append(i)
#                 else:
#                     invalid.append(i + 1)
#             valley = np.delete(valley, invalid)
#             wid = np.delete(wid, invalid)
#             p = np.delete(p, invalid)
#             act = np.delete(act, invalid)
#             num_peaks_v = valley.shape[0]
#         num_peaks = max(num_peaks_p, num_peaks_v)
#
#         delta = 0
#         if num_peaks == 2:
#             if num_peaks_p == 1:
#                 if len(uf.find_peaks(phases_i[max(valley):])) == 0:
#                     peaks = np.append(peaks, 720)
#                 else:
#                     peak_sec = uf.find_peaks(phases_i[max(valley):]) + max(valley)
#                     peaks = np.append(peaks, peak_sec)
#             two_largest = heapq.nlargest(2, phases_i[peaks])
#             delta = max(phases_i[peaks]) - two_largest[1]
#         elif num_peaks == 1:
#             if num_peaks_p == 0:
#                 if len(uf.find_peaks(phases_i[max(valley):])) == 0:
#                     peaks = np.append(peaks, 720)
#                 else:
#                     peak_sec = uf.find_peaks(phases_i[max(valley):]) + max(valley)
#                     peaks = np.append(peaks, peak_sec)
#             delta = max(phases_i[peaks])
#         elif num_peaks == 0:
#             delta = 0
#         delta_distribution[index] = delta
#
#     plt.figure(figsize=(8, 6), dpi=600)
#     sns.kdeplot(delta_distribution, fill=True, color=(0.7, 0.7, 0.7), alpha=0.7, clip=(0, None))
#     # plt.title('Density Plot of Data')
#     plt.xlabel('Difference Value', fontsize=font)
#     plt.ylabel('Density', fontsize=font)
#     plt.tick_params(axis='both', which='major', labelsize=numfont)
#     ax = plt.gca()
#     plt.ylim(0, 6)
#     plt.xlim(0, 1)
#     ax.set_xticks([0, 0.5, 1])
#     ax.set_yticks([0, 3, 6])
#     ax.spines['top'].set_visible(False)
#     ax.spines['right'].set_visible(False)
#     # plt.grid(True)
#     plt.savefig(figure_path + f'sigma_{numi:03d}.png', bbox_inches='tight')
#     plt.savefig(figure_path + f'sigma_{numi:03d}.eps', format='eps', bbox_inches='tight')
#     plt.close()
#     mean[numi], var[numi], variable[numi], skew[numi], kur[numi] = calc_distribution_feature(delta_distribution)
#
# np.savez(figure_path + 'sigma_data.npz', sigma=sigma, mean=mean, var=var, variable=variable, skew=skew, kur=kur)
#
# plot_and_save(sigma, mean, 'σ$_{m,syn}$', 'Mean', 0, 1, 'sigma_mean.png',
#               use_adjust_limits=True, figure_path=figure_path)
# plot_and_save(sigma, var, 'σ$_{m,syn}$', 'Std', 0, 2, 'sigma_std.png',
#               use_adjust_limits=True, figure_path=figure_path)
# plot_and_save(sigma, variable, 'σ$_{m,syn}$', 'Variable Coefficient', 0, 2, 'sigma_variable.png',
#               use_adjust_limits=True, figure_path=figure_path)
# plot_and_save(sigma, skew, 'σ$_{m,syn}$', 'Skewness', 0, 0, 'sigma_skew.png',
#               use_adjust_limits=True, figure_path=figure_path)
# plot_and_save(sigma, kur, 'σ$_{m,syn}$', 'Kurtosis', 0, 0, 'sigma_kur.png',
#               use_adjust_limits=True, figure_path=figure_path)

# figure_path = './figures_distribution/iext/'
# num = 30
# sigma = np.linspace(0, 100, num)
# mean = np.zeros(num)
# var = np.zeros(num)
# variable = np.zeros(num)
# skew = np.zeros(num)
# kur = np.zeros(num)
#
# for numi in range(num):
#     sigmai = sigma[numi]
#
#     N = 512
#     mbar = 150.8  # bimodal150 #unimodal151.2
#     var_m = 0.12  # 0.12
#     vbar = 0.5  # 0.4
#     J0 = 1
#     k0 = 5
#     J0 = J0 / N * 512
#     a = 0.4
#     tau = 3  # 1
#     tau_v = 144  # 48
#     dt = tau / 10
#     m = mbar * tau / tau_v
#     # kc=(1+tau/tau_v)*(1+2*m-tau/tau_v)*density*J0^2/(32*np.pi*a^2*(1+m)^4)
#     k = k0 / N * 512
#     A = np.sqrt(2 * np.pi * a ** 2)
#     alpha = 0.19
#     v = a / tau_v * vbar
#     T = 8 * np.pi / v
#
#
#     placefield = 2.5 * a
#
#     J = np.zeros(N)
#     J0 = 1  # 1
#     coordinatex = np.arange(-np.pi, np.pi, 2 * np.pi / N)
#     delta_z_squre = (coordinatex) ** 2
#     J = J0 / A * np.exp(-(delta_z_squre) / (2 * a ** 2))
#     J = np.roll(J, shift=int(N / 2))
#
#     net = CANN.CANN_1D(N, k, m, J, tau, tau_v, True)
#
#     I = np.zeros(N)
#
#     U_profile = np.zeros([int(T / dt), N])
#     Is = np.empty([int(T / dt), N], dtype=float)
#     positions = np.empty(int(T / dt), dtype=float)
#     times = np.empty(int(T / dt), dtype=float)
#
#     start = 0
#
#     for t in range(int(T / dt)):
#         np.random.seed(int(time.time() * 10 ** 7) % 2 ** 32)
#         z = start + v * t * dt
#         z = z % (2 * np.pi) - np.pi + start
#         delta_z = coordinatex - z
#         index = np.pi < abs(delta_z)
#         delta_z[index] = 2 * np.pi - abs(delta_z[index])
#         I_ext = alpha * np.exp(-(delta_z) ** 2 / (4 * a ** 2)) + sigmai * np.random.normal(0, 1, N) * alpha * 0.001
#         net.update(I_ext, dt)
#         U_profile[t] = net.U_bump
#         Is[t] = I_ext
#         positions[t] = z
#         times[t] = t * dt
#
#     U_profile = U_profile[int(T / dt / 2):]
#     positions = positions[int(T / dt / 2):]
#     T = T / 2
#
#     decoded_position = uf.complex_arg((U_profile * np.exp(1j * coordinatex)).sum(1) / U_profile.sum(1))  # (relative_loc*coordinate).sum(1)/relative_loc.sum(1) -positions
#     decoded_position = np.arcsin(np.sin((decoded_position.T - positions).T))
#
#     '''plt.figure()
#     plt.plot(U_profile)'''
#
#     smoothed_decoded_position = gaussian_filter(decoded_position, sigma=5)
#
#     # plt.figure()
#     # p2 = plt.plot(smoothed_decoded_position)
#     # plt.legend(['gaussian'])
#
#
#     # peaks
#     valleys = uf.find_valleys(smoothed_decoded_position)
#     begin = valleys[2]
#     if len(valleys) % 2 == 1:
#         end = valleys[-1]
#     else:
#         end = valleys[-2]
#     smoothed_decoded_position = smoothed_decoded_position[begin:end]
#     U_profile = U_profile[begin:end]
#
#     positions = positions[begin:end]
#     # print(positions.shape)
#     times = times[begin:end]
#     peaks = uf.find_peaks(smoothed_decoded_position)
#     # print(len(valleys))
#     valleys = uf.find_valleys(smoothed_decoded_position)
#     # print(len(valleys))
#     valleys = np.hstack([np.array([0]), valleys])
#     valleys = np.hstack([valleys, times.shape[0]])
#
#     phases = []
#
#     for i in range(1, valleys.shape[0], 1):
#         l = valleys[i] - valleys[i - 1]
#         for j in range(l):
#             phase = uf.my_round(j / l * 360)  # 720)
#             phases.append(phase)
#     phases = np.array(phases)
#     # print(valleys[-1],'phase',phases.shape)
#
#     phase_pos = np.zeros([721, int(2 * placefield / (2 * np.pi / N)) + 1])
#
#     cell_types = -np.ones(N)
#     delta_distribution = np.zeros(N)
#
#     for index in range(N):
#         activity = U_profile[:, index]
#         phases_i = np.zeros(721)
#         for tm in range(activity.shape[0]):
#             phase = phases[tm]
#             phases_i[int(phase / 0.5)] += activity[tm]
#
#         phases_extended = np.concatenate([phases_i, phases_i, phases_i])
#         phases_i = gaussian_filter(phases_extended, sigma=14)
#         phases_i = phases_i[721:1442]
#
#         phases_i /= phases_i.max()
#         phases_i -= phases_i.min()
#
#         # peaks
#         peaks = uf.find_peaks(phases_i)
#         peaks = np.array(peaks)
#
#         if len(peaks) == 0:
#             num_peaks_p = 0
#         else:
#             wid, _, _, _ = signal.peak_widths(phases_i, peaks)
#             p, _, _ = signal.peak_prominences(phases_i, peaks)
#             act = phases_i[peaks]
#             xxx = np.where(wid > 60)[0]
#             peaks = peaks[xxx]
#             wid = wid[xxx]
#             p = p[xxx]
#             act = act[xxx]
#             xxx = np.where(p > 0.05)[0]
#             peaks = peaks[xxx]
#             wid = wid[xxx]
#             p = p[xxx]
#             act = act[xxx]
#             min_value = phases_i.min()
#             xxx = np.where(act - min_value > 1 / 10 * (phases_i.max() - min_value))
#             dis = np.diff(peaks)
#             xxx = np.where(dis < 100)[0]
#             invalid = []
#             for i in xxx:
#                 if act[i] < act[i + 1]:
#                     invalid.append(i)
#                 else:
#                     invalid.append(i + 1)
#             peaks = np.delete(peaks, invalid)
#             wid = np.delete(wid, invalid)
#             p = np.delete(p, invalid)
#             act = np.delete(act, invalid)
#             num_peaks_p = peaks.shape[0]
#
#         valley = uf.find_peaks(-phases_i)
#         valley = np.array(valley)
#         if (len(valley) == 0):
#             num_peaks_v = 0
#         else:
#             wid, _, _, _ = signal.peak_widths(-phases_i, valley)
#             p, _, _ = signal.peak_prominences(-phases_i, valley)
#             act = -phases_i[valley]
#             xxx = np.where(wid > 60)[0]
#             valley = valley[xxx]
#             wid = wid[xxx]
#             p = p[xxx]
#             act = act[xxx]
#             xxx = np.where(p > 0.05)[0]
#             valley = valley[xxx]
#             wid = wid[xxx]
#             p = p[xxx]
#             act = act[xxx]
#             min_value = (-phases_i).min()
#             xxx = np.where(act - min_value > 1 / 10 * (-phases_i.max() - min_value))
#             dis = np.diff(valley)
#             xxx = np.where(dis < 100)[0]
#             invalid = []
#             for i in xxx:
#                 if act[i] < act[i + 1]:
#                     invalid.append(i)
#                 else:
#                     invalid.append(i + 1)
#             valley = np.delete(valley, invalid)
#             wid = np.delete(wid, invalid)
#             p = np.delete(p, invalid)
#             act = np.delete(act, invalid)
#             num_peaks_v = valley.shape[0]
#         num_peaks = max(num_peaks_p, num_peaks_v)
#
#         delta = 0
#         if num_peaks == 2:
#             if num_peaks_p == 1:
#                 if len(uf.find_peaks(phases_i[max(valley):])) == 0:
#                     peaks = np.append(peaks, 720)
#                 else:
#                     peak_sec = uf.find_peaks(phases_i[max(valley):]) + max(valley)
#                     peaks = np.append(peaks, peak_sec)
#             two_largest = heapq.nlargest(2, phases_i[peaks])
#             delta = max(phases_i[peaks]) - two_largest[1]
#         elif num_peaks == 1:
#             if num_peaks_p == 0:
#                 if len(uf.find_peaks(phases_i[max(valley):])) == 0:
#                     peaks = np.append(peaks, 720)
#                 else:
#                     peak_sec = uf.find_peaks(phases_i[max(valley):]) + max(valley)
#                     peaks = np.append(peaks, peak_sec)
#             delta = max(phases_i[peaks])
#         elif num_peaks == 0:
#             delta = 0
#         delta_distribution[index] = delta
#
#     plt.figure(figsize=(8, 6), dpi=600)
#     sns.kdeplot(delta_distribution, fill=True, color=(0.7, 0.7, 0.7), alpha=0.7, clip=(0, None))
#     # plt.title('Density Plot of Data')
#     plt.xlabel('Difference Value', fontsize=font)
#     plt.ylabel('Density', fontsize=font)
#     plt.tick_params(axis='both', which='major', labelsize=numfont)
#     ax = plt.gca()
#     plt.ylim(0, 6)
#     plt.xlim(0, 1)
#     ax.set_xticks([0, 0.5, 1])
#     ax.set_yticks([0, 3, 6])
#     ax.spines['top'].set_visible(False)
#     ax.spines['right'].set_visible(False)
#     # plt.grid(True)
#     plt.savefig(figure_path + f'sigma_{numi:03d}.png', bbox_inches='tight')
#     plt.savefig(figure_path + f'sigma_{numi:03d}.eps', format='eps', bbox_inches='tight')
#     plt.close()
#     mean[numi], var[numi], variable[numi], skew[numi], kur[numi] = calc_distribution_feature(delta_distribution)
#
# np.savez(figure_path + 'sigma_data.npz', sigma=sigma, mean=mean, var=var, variable=variable, skew=skew, kur=kur)
#
# np.savez(figure_path + 'sigma_data.npz', sigma=sigma, mean=mean, var=var, variable=variable, skew=skew, kur=kur)
#
# plot_and_save(sigma, mean, 'σ$_{noise}$', 'Mean', 0, 1, 'sigma_mean.png',
#               use_adjust_limits=True, figure_path=figure_path)
# plot_and_save(sigma, var, 'σ$_{noise}$', 'Std', 0, 2, 'sigma_std.png',
#               use_adjust_limits=True, figure_path=figure_path)
# plot_and_save(sigma, variable, 'σ$_{noise}$', 'Variable Coefficient', 0, 2, 'sigma_variable.png',
#               use_adjust_limits=True, figure_path=figure_path)
# plot_and_save(sigma, skew, 'σ$_{noise}$', 'Skewness', 0, 0, 'sigma_skew.png',
#               use_adjust_limits=True, figure_path=figure_path)
# plot_and_save(sigma, kur, 'σ$_{noise}$', 'Kurtosis', 0, 0, 'sigma_kur.png',
#               use_adjust_limits=True, figure_path=figure_path)
#

figure_path = './figures_distribution/Jnoise/'
num = 30
sigma = np.linspace(0, 0.01, num)
mean = np.zeros(num)
var = np.zeros(num)
variable = np.zeros(num)
skew = np.zeros(num)
kur = np.zeros(num)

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
    k = k0 / N * 512
    A = np.sqrt(2 * np.pi * a ** 2)
    alpha = 0.19
    v = a / tau_v * vbar
    T = 8 * np.pi / v

    np.random.seed(int(time.time() * 10 ** 7) % 2 ** 32)
    placefield = 2.5 * a

    J = np.zeros(N)
    J0 = 1  # 1
    coordinatex = np.arange(-np.pi, np.pi, 2 * np.pi / N)
    delta_z_squre = (coordinatex) ** 2
    J = J0 / A * np.exp(-(delta_z_squre) / (2 * a ** 2)) + sigmai * np.random.normal(0, 1, N)
    J = np.roll(J, shift=int(N / 2))

    net = CANN.CANN_1D(N, k, m, J, tau, tau_v, True)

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

    smoothed_decoded_position = gaussian_filter(decoded_position, sigma=5)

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
    delta_distribution = np.zeros(N)

    for index in range(N):
        activity = U_profile[:, index]
        phases_i = np.zeros(721)
        for tm in range(activity.shape[0]):
            phase = phases[tm]
            phases_i[int(phase / 0.5)] += activity[tm]

        phases_extended = np.concatenate([phases_i, phases_i, phases_i])
        phases_i = gaussian_filter(phases_extended, sigma=14)
        phases_i = phases_i[721:1442]

        phases_i /= phases_i.max()
        phases_i -= phases_i.min()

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

        valley = uf.find_peaks(-phases_i)
        valley = np.array(valley)
        if (len(valley) == 0):
            num_peaks_v = 0
        else:
            wid, _, _, _ = signal.peak_widths(-phases_i, valley)
            p, _, _ = signal.peak_prominences(-phases_i, valley)
            act = -phases_i[valley]
            xxx = np.where(wid > 60)[0]
            valley = valley[xxx]
            wid = wid[xxx]
            p = p[xxx]
            act = act[xxx]
            xxx = np.where(p > 0.05)[0]
            valley = valley[xxx]
            wid = wid[xxx]
            p = p[xxx]
            act = act[xxx]
            min_value = (-phases_i).min()
            xxx = np.where(act - min_value > 1 / 10 * (-phases_i.max() - min_value))
            dis = np.diff(valley)
            xxx = np.where(dis < 100)[0]
            invalid = []
            for i in xxx:
                if act[i] < act[i + 1]:
                    invalid.append(i)
                else:
                    invalid.append(i + 1)
            valley = np.delete(valley, invalid)
            wid = np.delete(wid, invalid)
            p = np.delete(p, invalid)
            act = np.delete(act, invalid)
            num_peaks_v = valley.shape[0]
        num_peaks = max(num_peaks_p, num_peaks_v)

        delta = 0
        if num_peaks == 2:
            if num_peaks_p == 1:
                if len(uf.find_peaks(phases_i[max(valley):])) == 0:
                    peaks = np.append(peaks, 720)
                else:
                    peak_sec = uf.find_peaks(phases_i[max(valley):]) + max(valley)
                    peaks = np.append(peaks, peak_sec)
            two_largest = heapq.nlargest(2, phases_i[peaks])
            delta = max(phases_i[peaks]) - two_largest[1]
        elif num_peaks == 1:
            if num_peaks_p == 0:
                if len(uf.find_peaks(phases_i[max(valley):])) == 0:
                    peaks = np.append(peaks, 720)
                else:
                    peak_sec = uf.find_peaks(phases_i[max(valley):]) + max(valley)
                    peaks = np.append(peaks, peak_sec)
            delta = max(phases_i[peaks])
        elif num_peaks == 0:
            delta = 0
        delta_distribution[index] = delta

    plt.figure(figsize=(8, 6), dpi=600)
    sns.kdeplot(delta_distribution, fill=True, color=(0.7, 0.7, 0.7), alpha=0.7, clip=(0, None))
    # plt.title('Density Plot of Data')
    plt.xlabel('Difference Value', fontsize=font)
    plt.ylabel('Density', fontsize=font)
    plt.tick_params(axis='both', which='major', labelsize=numfont)
    ax = plt.gca()
    plt.ylim(0, 6)
    plt.xlim(0, 1)
    ax.set_xticks([0, 0.5, 1])
    ax.set_yticks([0, 3, 6])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    # plt.grid(True)
    plt.savefig(figure_path + f'sigma_{numi:03d}.png', bbox_inches='tight')
    plt.savefig(figure_path + f'sigma_{numi:03d}.eps', format='eps', bbox_inches='tight')
    plt.close()
    mean[numi], var[numi], variable[numi], skew[numi], kur[numi] = calc_distribution_feature(delta_distribution)

np.savez(figure_path + 'sigma_data.npz', sigma=sigma, mean=mean, var=var, variable=variable, skew=skew, kur=kur)

plot_and_save(sigma, mean, 'σ$_{J,noise}$', 'Mean', 4, 2, 'sigma_mean.png',
              use_adjust_limits=True, figure_path=figure_path)
plot_and_save(sigma, var, 'σ$_{J,noise}$', 'Std', 4, 2, 'sigma_std.png',
              use_adjust_limits=True, figure_path=figure_path)
plot_and_save(sigma, variable, 'σ$_{J,noise}$', 'Variable Coefficient', 4, 2, 'sigma_variable.png',
              use_adjust_limits=True, figure_path=figure_path)
plot_and_save(sigma, skew, 'σ$_{J,noise}$', 'Skewness', 4, 0, 'sigma_skew.png',
              use_adjust_limits=True, figure_path=figure_path)
plot_and_save(sigma, kur, 'σ$_{J,noise}$', 'Kurtosis', 4, 0, 'sigma_kur.png',
              use_adjust_limits=True, figure_path=figure_path)