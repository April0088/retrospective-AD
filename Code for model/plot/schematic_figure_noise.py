import numpy as np
import matplotlib.pyplot as plt

# 参数设定
N = 10000         # 生成样本数
sigmai = 2.0      # 噪声标准差，可根据需要调整

# 生成噪声
noise = sigmai * np.random.normal(0, 1, N)

# 绘制噪声直方图
plt.figure(figsize=(8, 4))
count, bins, _ = plt.hist(noise, bins=50, density=True, alpha=0.6, color='#FFB6C1', edgecolor='#C1DADB', linewidth=0.5)

# 计算正态分布概率密度函数
x = np.linspace(bins[0], bins[-1], 100)
pdf = (1 / (sigmai * np.sqrt(2 * np.pi))) * np.exp(- (x ** 2) / (2 * sigmai ** 2))

# 绘制理论正态分布曲线
plt.plot(x, pdf, 'k', linewidth=2)
plt.axis('off')
plt.show()

import numpy as np
import matplotlib.pyplot as plt

# 定义分界节点数值：这里设 lg3 = log10(3)
bound_left = -np.log10(3)   # 约 -0.4771
bound_mid  = 0
bound_right = np.log10(3)   # 约 0.4771

# 定义x轴范围（这里设为[-1, 1]）
x_min, x_max = -1, 1

# 定义各区域背景颜色（浅色）与对应的文字颜色（深色）
# Region 1 (< -lg3): Unimodal Dominant
bg_color1 = '#ffcccc'   # 浅红色
text_color1 = '#cc0000' # 深红色

# Region 2 (-lg3 to 0): Unimodal Majority
bg_color2 = '#ccffcc'   # 浅绿色
text_color2 = '#006600' # 深绿色

# Region 3 (0 to lg3): Bimodal Majority
bg_color3 = '#ccccff'   # 浅蓝色
text_color3 = '#000099' # 深蓝色

# Region 4 (> lg3): Bimodal Dominant
bg_color4 = '#ffffcc'   # 浅黄色
text_color4 = '#b38f00' # 深金色

# 创建图形与坐标轴，设定足够的高度用于放置背景和文本
fig, ax = plt.subplots(figsize=(10, 2))

# 仅在坐标轴上方 (y=0.5到1) 填充背景色
ax.axvspan(x_min, bound_left, ymin=0.5, ymax=1, facecolor=bg_color1, alpha=0.8)
ax.axvspan(bound_left, bound_mid, ymin=0.5, ymax=1, facecolor=bg_color2, alpha=0.8)
ax.axvspan(bound_mid, bound_right, ymin=0.5, ymax=1, facecolor=bg_color3, alpha=0.8)
ax.axvspan(bound_right, x_max, ymin=0.5, ymax=1, facecolor=bg_color4, alpha=0.8)

# 绘制水平坐标轴（使用带箭头的注解实现）  
# 从 x_min 到 x_max 在 y=0.5处画一条带箭头的直线
ax.annotate('', xy=(x_max, 0.5), xytext=(x_min, 0.5),
            arrowprops=dict(arrowstyle="->", lw=2, color='black'))

# 在分界节点位置绘制垂直小刻度线（短线）
for x in [bound_left, bound_mid, bound_right]:
    ax.vlines(x, 0.45, 0.55, color='black', linewidth=2)

# 在各区域添加标签，并放置在区域中部（上半部），使用对应的深色文字
ax.text((x_min+bound_left)/2, 0.8, 'Unimodal Dominant', ha='center', va='center', fontsize=15, color=text_color1)
ax.text((bound_left+bound_mid)/2, 0.8, 'Unimodal Majority', ha='center', va='center', fontsize=15, color=text_color2)
ax.text((bound_mid+bound_right)/2, 0.8, 'Bimodal Majority', ha='center', va='center', fontsize=15, color=text_color3)
ax.text((bound_right+x_max)/2, 0.8, 'Bimodal Dominant', ha='center', va='center', fontsize=15, color=text_color4)

# 在分界线附近添加节点标签
ax.text(bound_left, 0.35, '-lg3', ha='center', va='center', fontsize=15)
ax.text(bound_mid, 0.35, '0', ha='center', va='center', fontsize=15)
ax.text(bound_right, 0.35, 'lg3', ha='center', va='center', fontsize=15)

# 添加x轴标题
fig.text(0.5, 0.15, 'lg(bimodal cells/unimodal cells)', ha='center', va='center', fontsize=14)

# 设置坐标范围与去除坐标轴多余部分
ax.set_xlim(x_min, x_max)
ax.set_ylim(0, 1)
ax.axis('off')

plt.tight_layout()
plt.show()