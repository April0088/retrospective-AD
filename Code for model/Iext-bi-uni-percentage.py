import numpy as np
import matplotlib.pylab as plt
import matplotlib.animation as am
import sys
import time

sys.path.append('../../')
import CANN_mod.CANN_1D.CANN_1D as CANN
import useful_functions as uf

from scipy import signal
import scipy
import matplotlib as mt
from matplotlib.ticker import PercentFormatter
import matplotlib.gridspec as gs

mt.rcParams['pdf.fonttype'] = 42
numfont = 20
font = 20

figure_path = './figures_FR/'

def judge_precentage(bi_uni):
    if bi_uni < -256:
        typ = 0 # uni dominant
    elif bi_uni < 0:
        typ = 1 # uni majority
    elif bi_uni < 256:
        typ = 2 # bi majority
    else:
        typ = 3 # bi dominant
    return typ

J0 = 1
a = 0.4
A = np.sqrt(2 * np.pi * a ** 2)

loops = 100
num = 30
current_cell_type = np.zeros((num, 4))
bi_uni_all = np.zeros((num, loops))
sigma = np.linspace(0, 100, num)
for numi in range(num):
    sigmai = sigma[numi]

    N = 512
    mbar = 150.8  # bimodal150 #unimodal151.2
    var_m = 0.12  # 0.12
    vbar = 0.5  # 0.4
    k0 = 5
    a = 0.4
    tau = 3  # 1
    tau_v = 144  # 48
    dt = tau / 10
    # kc=(1+tau/tau_v)*(1+2*m-tau/tau_v)*density*J0^2/(32*np.pi*a^2*(1+m)^4)
    k = k0 / N * 512
    A = np.sqrt(2 * np.pi * a ** 2)
    alpha = 0.19
    v = a / tau_v * vbar


    placefield = 2.5 * a

    for loop in range(loops):
        print('current loop:{}, current sigma num:{}'.format(loop, numi))

        T = 8 * np.pi / v
        J = np.zeros(N)
        J0 = 1  # 1
        coordinatex = np.arange(-np.pi, np.pi, 2 * np.pi / N)
        delta_z_squre = (coordinatex) ** 2

        J = J0 / A * np.exp(-(delta_z_squre) / (2 * a ** 2))
        J = np.roll(J, shift=int(N / 2))
        m = mbar * tau / tau_v

        net = CANN.CANN_1D(N, k, m, J, tau, tau_v, True)

        I = np.zeros(N)

        U_profile = np.zeros([int(T / dt), N])
        Is = np.empty([int(T / dt), N], dtype=float)
        positions = np.empty(int(T / dt), dtype=float)
        times = np.empty(int(T / dt), dtype=float)

        start = 0

        for t in range(int(T / dt)):
            np.random.seed(int(time.time() * 10 ** 7) % 2 ** 32)
            z = start + v * t * dt
            z = z % (2 * np.pi) - np.pi + start
            delta_z = coordinatex - z
            index = np.pi < abs(delta_z)
            delta_z[index] = 2 * np.pi - abs(delta_z[index])
            I_ext = alpha * np.exp(-(delta_z) ** 2 / (4 * a ** 2)) + sigmai * np.random.normal(0, 1, N) * alpha * 0.001
            net.update(I_ext, dt)
            U_profile[t] = net.U_bump
            Is[t] = I_ext
            positions[t] = z
            times[t] = t * dt

        U_profile = U_profile[int(T / dt / 2):]
        positions = positions[int(T / dt / 2):]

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
            for tim in range(activity.shape[0]):
                phase = phases[tim]
                phases_i_raw[int(phase / 0.5)] += activity[tim]

            phases_i = scipy.ndimage.filters.gaussian_filter(phases_i_raw, sigma=14)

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
        bi_uni = num_bi - num_uni
        typ = judge_precentage(bi_uni)
        bi_uni_all[numi, loop] = bi_uni
        current_cell_type[numi, typ] += 1

np.savez(figure_path + 'Iext_bi_uni_percentage.npz', sigma=sigma, current_cell_type=current_cell_type, bi_uni_all=bi_uni_all)

# # Plot
# plt.figure(figsize=(10, 6))
# plt.plot(sigma, current_cell_type[:, 0] / loops, label='uni-dominant', color='r')
# plt.plot(sigma, current_cell_type[:, 1] / loops, label='uni-majority', color='g')
# plt.plot(sigma, current_cell_type[:, 2] / loops, label='bi-majority', color='b')
# plt.plot(sigma, current_cell_type[:, 3] / loops, label='bi-dominant', color='y')
# plt.xlabel('σ$_{noise}$', fontsize=font)
# plt.ylabel('Percentage of Mode Occurrences (%)', fontsize=font)
# plt.ylim(0, 1)
# plt.xlim(sigma[0], sigma[-1])
# plt.gca().yaxis.set_major_formatter(PercentFormatter(xmax=1))
# # plt.title('Bi-uni Percentage vs. Sigma', fontsize=16)
# plt.grid(True, linestyle='--', alpha=0.7)
# plt.legend(fontsize=numfont - 2, loc='upper left')
# plt.tick_params(axis='both', which='major', labelsize=numfont)
# plt.tight_layout()
# plt.savefig(figure_path + f'Iext_percentage.png')
# plt.savefig(figure_path + f'Iext_percentage.eps', format='eps', bbox_inches='tight')
