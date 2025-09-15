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

def plot_and_save_percentage(x, y, xlabel, ylabel, x_decimal=0, filename=None,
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


data = np.load(figure_path + 'sigma_bi_uni_data.npz')
sigma = data['sigma']
bi_uni = data['bi_uni']
plot_and_save_percentage(sigma, (512 + bi_uni) / 1024, 'σ$_{k}$',
                        'bimodal cells ratio',
                        x_decimal=0, filename='k-figure.png', figure_path=figure_path)