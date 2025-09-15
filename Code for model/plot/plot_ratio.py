import numpy as np

import os
import numpy as np
import matplotlib.pyplot as plt

def plot_and_save_percentage(x,
                             y_mean,
                             y_std,
                             xlabel,
                             ylabel,
                             x_decimal=0,
                             filename=None,
                             figure_path='./figures_FR/',
                             font=20,
                             numfont=20,
                             figsize=(6, 6),
                             dpi=600):

    plt.figure(figsize=figsize, dpi=dpi)
    ax = plt.gca()

    y_lower = y_mean - y_std
    y_upper = y_mean + y_std
    y_lower = np.clip(y_lower, 0, 1)
    y_upper = np.clip(y_upper, 0, 1)

    ax.fill_between(x, y_lower, y_upper,
                    color='lightgray', alpha=0.5)

    ax.plot(x, y_mean,
            marker='o', color='k',
            clip_on=False)
    ax.scatter(
        x[0], y_mean[0],
        color='blue',
        s=12 ** 2,
        clip_on=False,
        zorder=5
    )
    ax.scatter(
        x[-1], y_mean[-1],
        color='red',
        s=12 ** 2,
        clip_on=False,
        zorder=5
    )

    ax.set_xlabel(xlabel, fontsize=font)
    ax.set_ylabel(ylabel, fontsize=font)
    ax.tick_params(axis='both', which='major', labelsize=numfont)

    x_ticks = np.linspace(x[0], x[-1], 5)
    tick_interval = (x[-1] - x[0]) / 8
    xlim = (x[0] - tick_interval, x[-1] + tick_interval)

    ax.set_xlim(xlim)
    ax.set_xticks(x_ticks)
    x_format = f"{{:.{x_decimal}f}}"
    xtick_labels = [x_format.format(pos) for pos in x_ticks]
    ax.set_xticklabels(xtick_labels)

    ax.set_ylim(0, 1)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_yticklabels(['0%', '25%', '50%', '75%', '100%'])

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    ax.legend(frameon=False, fontsize=numfont)

    if filename:
        os.makedirs(figure_path, exist_ok=True)
        plt.tight_layout()
        png_path = os.path.join(figure_path, filename)
        eps_path = os.path.splitext(png_path)[0] + '.eps'
        plt.savefig(png_path, bbox_inches='tight')
        plt.savefig(eps_path, format='eps',
                    bbox_inches='tight',
                    transparent=False,
                    facecolor='white')
        plt.close()



data_path = './figures_FR/Iext_bi_uni_percentage.npz'
data = np.load(data_path)
sigma = data['sigma']
bi_uni_all = data['bi_uni_all']

mean = np.mean(bi_uni_all, axis=1)
mean = (512 + mean) / 1024
std = np.std(bi_uni_all, axis=1)
std = std / 1024
# print(mean.shape)
# print(std.shape)

plot_and_save_percentage(sigma, mean, std, 'σ$_{I,noise}$',
                        'bimodal cells ratio',
                        x_decimal=0, filename='Iext-figure.png', figure_path='./figures_FR/')


data_path = './figures_FR/m_bi_uni_percentage.npz'
data = np.load(data_path)
sigma = data['sigma']
bi_uni_all = data['bi_uni_all']

mean = np.mean(bi_uni_all, axis=1)
mean = (512 + mean) / 1024
std = np.std(bi_uni_all, axis=1)
std = std / 1024
# print(mean.shape)
# print(std.shape)

plot_and_save_percentage(sigma, mean, std, 'σ$_{m,noise}$',
                        'bimodal cells ratio',
                        x_decimal=0, filename='m-figure.png', figure_path='./figures_FR/')


data_path = './figures_FR/bi_uni_percentage.npz'
data = np.load(data_path)
sigma = data['sigma']
bi_uni_all = data['bi_uni_all']

mean = np.mean(bi_uni_all, axis=1)
mean = (512 + mean) / 1024
std = np.std(bi_uni_all, axis=1)
std = std / 1024
# print(mean.shape)
# print(std.shape)

plot_and_save_percentage(sigma, mean, std, 'σ$_{J,noise}$',
                        'bimodal cells ratio',
                        x_decimal=3, filename='J-figure.png', figure_path='./figures_FR/')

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

    x_range = x[-1] - x[0]
    tick_interval = x_range / 8
    xlim = (x[0] - tick_interval, x[-1] + tick_interval)
    ax.set_xlim(xlim)

    if use_adjust_limits:
        y_min, y_max, y_step = adjust_y_limits(y)
        ax.set_ylim(y_min, y_max)

        x_ticks = np.linspace(x[0], x[-1], 5)
        y_ticks = np.arange(y_min, y_max + y_step / 2, y_step * 2)
        ax.set_xticks(x_ticks)
        ax.set_yticks(y_ticks)

        x_format = f"{{:.{x_decimal}f}}"
        y_format = f"{{:.{y_decimal}f}}"
        xtick_labels = [x_format.format(pos) for pos in x_ticks]
        ytick_labels = [y_format.format(pos) for pos in y_ticks]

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

figure_path = './figures_distribution/m/'
data = np.load(figure_path + 'sigma_data.npz')
sigma = data['sigma']
mean = data['mean']
var = data['var']
variable = data['variable']
skew = data['skew']
kur = data['kur']
plot_and_save(sigma, mean, 'σ$_{m,noise}$', 'Mean', 0, 1, 'sigma_mean.png',
              use_adjust_limits=True, figure_path=figure_path)
plot_and_save(sigma, var, 'σ$_{m,noise}$', 'Std', 0, 1, 'sigma_std.png',
              use_adjust_limits=True, figure_path=figure_path)
plot_and_save(sigma, variable, 'σ$_{m,noise}$', 'CV', 0, 2, 'sigma_variable.png',
              use_adjust_limits=True, figure_path=figure_path)
plot_and_save(sigma, skew, 'σ$_{m,noise}$', 'Skewness', 0, 0, 'sigma_skew.png',
              use_adjust_limits=True, figure_path=figure_path)
plot_and_save(sigma, kur, 'σ$_{m,noise}$', 'Kurtosis', 0, 0, 'sigma_kur.png',
              use_adjust_limits=True, figure_path=figure_path)

figure_path = './figures_distribution/iext/'
data = np.load(figure_path + 'sigma_data.npz')
sigma = data['sigma']
mean = data['mean']
var = data['var']
variable = data['variable']
skew = data['skew']
kur = data['kur']
plot_and_save(sigma, mean, 'σ$_{I,noise}$', 'Mean', 0, 1, 'sigma_mean.png',
              use_adjust_limits=True, figure_path=figure_path)
plot_and_save(sigma, var, 'σ$_{I,noise}$', 'Std', 0, 2, 'sigma_std.png',
              use_adjust_limits=True, figure_path=figure_path)
plot_and_save(sigma, variable, 'σ$_{I,noise}$', 'CV', 0, 2, 'sigma_variable.png',
              use_adjust_limits=True, figure_path=figure_path)
plot_and_save(sigma, skew, 'σ$_{I,noise}$', 'Skewness', 0, 0, 'sigma_skew.png',
              use_adjust_limits=True, figure_path=figure_path)
plot_and_save(sigma, kur, 'σ$_{I,noise}$', 'Kurtosis', 0, 0, 'sigma_kur.png',
              use_adjust_limits=True, figure_path=figure_path)

figure_path = './figures_distribution/Jnoise/'
data = np.load(figure_path + 'sigma_data.npz')
sigma = data['sigma']
mean = data['mean']
var = data['var']
variable = data['variable']
skew = data['skew']
kur = data['kur']
plot_and_save(sigma, mean, 'σ$_{J,noise}$', 'Mean', 4, 1, 'sigma_mean.png',
              use_adjust_limits=True, figure_path=figure_path)
plot_and_save(sigma, var, 'σ$_{J,noise}$', 'Std', 4, 2, 'sigma_std.png',
              use_adjust_limits=True, figure_path=figure_path)
plot_and_save(sigma, variable, 'σ$_{J,noise}$', 'CV', 4, 2, 'sigma_variable.png',
              use_adjust_limits=True, figure_path=figure_path)
plot_and_save(sigma, skew, 'σ$_{J,noise}$', 'Skewness', 4, 0, 'sigma_skew.png',
              use_adjust_limits=True, figure_path=figure_path)
plot_and_save(sigma, kur, 'σ$_{J,noise}$', 'Kurtosis', 4, 0, 'sigma_kur.png',
              use_adjust_limits=True, figure_path=figure_path)