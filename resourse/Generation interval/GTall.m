clc;
close all;
clear all;

% 初始化参数
num_groups = 10;    % 组数 1-20
num_steps = 2500;    % 步数 0-500 (包含0，所以是501个点)
all_data = cell(num_groups, num_steps);  % 使用cell数组存储所有数据点

% 读取数据
for name = 0:num_groups
    for t = 0:num_steps
        % 生成文件名
        filename = sprintf('%d %d GTslice.txt', name, t);
        
        % 读取数据
        try
            fileID = fopen(filename, 'r');
            if fileID == -1
                error('文件不存在');
            end
            A = fscanf(fileID, '%f');  % 读取所有数值作为列向量
            fclose(fileID);
            
            % 去除0值并存储到cell数组
            A = A(A ~= 0);
            all_data{name+1, t+1} = A;  % t+1 因为索引从1开始
            
        catch
            fprintf('无法读取文件: %s\n', filename);
            all_data{name+1, t+1} = []; % 存储空数组
        end
    end
end

% 计算每步的系综平均
mean_values = zeros(1, num_steps);
for step = 1:num_steps
    combined_data = [];
    for group = 0:num_groups
        data = all_data{group+1, step};
        combined_data = [combined_data; data];
    end
    if ~isempty(combined_data)
        mean_values(step) = mean(combined_data);
    else
        mean_values(step) = NaN; % 无数据时设为NaN
    end
end

% 绘制系综平均曲线
figure(1);
plot(1:num_steps, mean_values, 'b-', 'LineWidth', 2);
xlabel('步数');
ylabel('系综平均');
title('0-500步的系综平均变化');
grid on;

% 指定步数N的分布图（例如N=200）
N = 1600;
step_N_data = [];
for group = 1:num_groups
    data = all_data{group, N+1};
    step_N_data = [step_N_data; data];
end

% 绘制直方图
figure(2);
if ~isempty(step_N_data)
    histogram(step_N_data, 'Normalization', 'probability', 'BinWidth', 1);
    xlabel('数值');
    ylabel('概率');
    title(sprintf('第%d步的概率分布', N));
    grid on;
else
    fprintf('第%d步无有效数据\n', N);
end

% 输出统计信息
if ~isempty(step_N_data)
    [counts, edges] = histcounts(step_N_data, 'BinWidth', 1, 'Normalization', 'probability');
    bin_centers = edges(1:end-1) + 0.5;
    
    fprintf('\n第%d步分布统计:\n', N);
    fprintf('区间中心\t概率\n');
    for i = 1:length(counts)
        fprintf('%.1f\t\t%.4f\n', bin_centers(i), counts(i));
    end
    
    fprintf('\n统计量:\n');
    fprintf('数据点数: %d\n', length(step_N_data));
    fprintf('均值: %.2f\n', mean(step_N_data));
    fprintf('标准差: %.2f\n', std(step_N_data));
else
    fprintf('\n第%d步无有效数据可供统计\n', N);
end
