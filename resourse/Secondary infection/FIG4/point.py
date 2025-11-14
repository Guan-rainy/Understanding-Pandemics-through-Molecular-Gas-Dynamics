import numpy as np

# 读取文件
filename = "0 - 副本.txt"
data = []

with open(filename, 'r') as file:
    for line in file:
        row = [float(x) for x in line.strip().split()]
        sum_3_4 = row[2] + row[3]
        row.append(sum_3_4)
        data.append(row)

data = np.array(data)

# 1. 找出第五列大于100的第一个第一列值
col5_gt_100 = data[data[:, 4] > 100, 0][0]  # 只取第一个值
print(f"第五列大于100对应的第一列值：{col5_gt_100}")

# 2. 找出第三列+第四列的最大值对应的第一列值
sum_3_4 = data[:, -1]
max_sum = np.max(sum_3_4)
max_sum_index = np.argmax(sum_3_4)
max_sum_x = data[max_sum_index, 0]
# 加672并减去第一个输出值
adjusted_max_x = max_sum_x + 672 - col5_gt_100
print(f"调整后的最大和对应的第一列值：{adjusted_max_x}")

# 3. 找出最接近最大值一半的值（小于最大值对应的x）
half_max = max_sum / 2
smaller_data = data[data[:, 0] < max_sum_x]
if len(smaller_data) > 0:
    diff_to_half = np.abs(smaller_data[:, -1] - half_max)
    closest_smaller_index = np.argmin(diff_to_half)
    closest_smaller_x = smaller_data[closest_smaller_index, 0]
    # 加672并减去第一个输出值
    adjusted_smaller_x = closest_smaller_x + 672 - col5_gt_100
    print(f"调整后的小于最大值x的最接近半值对应的第一列值：{adjusted_smaller_x}")

# 4. 找出最接近最大值一半的值（大于最大值对应的x）
larger_data = data[data[:, 0] > max_sum_x]
if len(larger_data) > 0:
    diff_to_half = np.abs(larger_data[:, -1] - half_max)
    closest_larger_index = np.argmin(diff_to_half)
    closest_larger_x = larger_data[closest_larger_index, 0]
    # 加672并减去第一个输出值
    adjusted_larger_x = closest_larger_x + 672 - col5_gt_100
    print(f"调整后的大于最大值x的最接近半值对应的第一列值：{adjusted_larger_x}")