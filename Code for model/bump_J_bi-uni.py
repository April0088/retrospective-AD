import numpy as np
import matplotlib.pylab as plt
import matplotlib.animation as am
import sys

sys.path.append('../../')
import CANN_mod.CANN_1D.CANN_1D as CANN
import useful_functions as uf

from scipy import signal
import scipy
import matplotlib as mt
import matplotlib.gridspec as gs

mt.rcParams['pdf.fonttype'] = 42

figure_path = './figures_FR/'

J0 = 1
a = 0.4
A = np.sqrt(2 * np.pi * a ** 2)
Jmax = J0 / A / 100

num = 30
bi_uni = np.zeros(num)
sigma = np.linspace(0, Jmax, num)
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
    m = mbar * tau / tau_v
    # kc=(1+tau/tau_v)*(1+2*m-tau/tau_v)*density*J0^2/(32*np.pi*a^2*(1+m)^4)
    k = k0 / N * 512
    A = np.sqrt(2 * np.pi * a ** 2)
    alpha = 0.19
    v = a / tau_v * vbar
    T = 8 * np.pi / v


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
    bi_uni[numi] = num_bi - num_uni

    # plot all
    phases_extended = np.concatenate([phases_uni, phases_uni, phases_uni])
    phases_filtered = scipy.ndimage.filters.gaussian_filter(phases_extended, sigma=14)
    phases_uni = phases_filtered[721:1442]
    phases_extended = np.concatenate([phases_bi, phases_bi, phases_bi])
    phases_filtered = scipy.ndimage.filters.gaussian_filter(phases_extended, sigma=14)
    phases_bi = phases_filtered[721:1442]

    phases_uni = phases_uni * num_uni / (max(phases_uni) + min(phases_uni)) / (num_uni + num_bi)
    phases_bi = phases_bi * num_bi / (max(phases_bi) + min(phases_bi)) / (num_uni + num_bi)
    phases_plotout = phases_bi + phases_uni
    plt.figure(figsize=(10, 6))
    plt.plot(phases_uni, color='red', label='unimodal')
    plt.plot(phases_bi, color='blue', label='bimodal')
    plt.plot(phases_plotout, color='green', label='unimodal + bimodal')
    plt.xlabel('Theta Phase', fontsize=14)
    plt.ylabel('Firing Rate Index', fontsize=14)
    plt.legend(fontsize=12, loc='upper right')
    plt.tight_layout()
    plt.savefig(figure_path + f'sigma_{numi:03d}.png')

# Plot
plt.figure(figsize=(10, 6))
plt.plot(sigma, bi_uni, marker='o')
plt.xlabel('Sigma', fontsize=14)
plt.ylabel('Bi-uni', fontsize=14)
plt.title('Bi-uni vs. Sigma', fontsize=16)
plt.grid(True, linestyle='--', alpha=0.7)
plt.legend(fontsize=12)
plt.tight_layout()
plt.savefig(figure_path + f'sigma_fr.png')
