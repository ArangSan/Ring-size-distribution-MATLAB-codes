clear all; clc; close all;
set(0, 'DefaultAxesFontName', 'Times New Roman');
set(0, 'DefaultTextFontName', 'Times New Roman');
set(0, 'DefaultAxesFontSize', 12);
set(0, 'DefaultTextFontSize', 12);

% Load all datasets into a cell array for convenience
dataFiles = {'data_Ag0.mat','data_Ag1.mat', 'data_Ag2.mat', 'data_Ag3.mat',...
    'data_Ag5.mat', 'data_Ag8.mat','data_Ag10.mat'};

%%
numFiles = numel(dataFiles);
ringAll = cell(numFiles,1);

for i = 1:numFiles
    tmp = load(dataFiles{i});
    ringAll{i} = tmp.dataStruct.ringstat;   % store ring statistics
end

% Subplot layout
figure('Units','normalized','Position',[0.1,0.1, 0.85,0.8]);
tiledlayout(2,4, 'Padding','compact','TileSpacing','compact');  % 4x2 grid
set(gcf, 'DefaultAxesFontName', 'Times New Roman', 'DefaultAxesFontSize', 16, ...
 'DefaultTextFontName', 'Times New Roman', 'DefaultTextFontSize', 18);

for i = 1:numFiles
    nexttile; grid on;
    hold on;
    
    % Call your plotting function
    ringsize_plot(ringAll{i});
    
    % Clean title: remove "data_" and ".mat"
    titleName = erase(dataFiles{i}, '.mat');
    title(sprintf('%s', strrep(titleName,'data_','')));
    
    hold off;
end

% Only one legend (to avoid repetition)
lgd = legend('show','Location','southoutside','Orientation','horizontal');
lgd.Layout.Tile = 'south';  % place legend outside tiled layout

exportgraphics(gcf, 'RingStats.png', 'Resolution', 300);

%%
function ringsize_plot(ringstat)
y=ringstat;
y=y/sum(y);

xlabel('Ring size number');   ylabel('Number of normalized ring size');
xlim([0, length(y)/2]); ylim([0,inf]);
nidx = 1:length(y);
b = bar(y, 'EdgeColor', 'None', 'FaceAlpha', 0.5, 'HandleVisibility', 'off');

% Normalize y-values to [0, 1] for colormap scaling
r_norm = (y-min(y))/(max(y)-min(y));
COLOR = colormap(cool(256)); % Using 'cool' colormap as in your code
n_colors = size(COLOR,1);
color_indices = round(r_norm*(n_colors-1))+1;
for i = 1:length(color_indices)
    b.FaceColor = 'flat';
    b.CData(i,:) = COLOR(color_indices(i),:);
end
colormap(COLOR);

c = colorbar;
min_y = floor(min(y));
max_y = ceil(max(y));
num_ticks = 9;
c.Ticks = linspace(0, 1, num_ticks); % Normalized ticks for colormap
c.TickLabels = num2str(linspace(min_y, max_y, num_ticks)'); % Integer labels

plot(nidx, y, 'b-', 'Linewidth', 1.5, 'HandleVisibility', 'off')
plot(nidx(y~=0), y(y~=0), 'b^', 'MarkerFaceColor', 'b', 'Linewidth', 2, 'DisplayName', 'Ring Size')

% options = fitoptions('Method','SmoothingSpline', 'SmoothingParam',0.9);
% [f,gof,out] = fit(nidx', y','smoothingspline', options);
% y_fit = feval(f,nidx);
% plot(nidx', y_fit, 'r-.', 'LineWidth', 1.5, 'DisplayName', 'Smoothing Spline')
drawnow
end