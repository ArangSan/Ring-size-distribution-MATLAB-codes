clear all; clc; close all;

files = {'Ag0.xyz', 'Ag1.xyz', 'Ag2.xyz', 'Ag3.xyz', ...
    'Ag5.xyz', 'Ag8.xyz', 'Ag10.xyz'};
numFiles = numel(files);

matFiles = strcat('data_', {'Ag0','Ag1','Ag2','Ag3','Ag5','Ag8','Ag10'}, '.mat');

for i = 1:numFiles
    [atoms{i}, boxDims{i}] = XYZ(files{i});
    
    loadedData = load(matFiles{i});
    target{i} = loadedData.dataStruct.ringstat;
end

voxelSize = [32 32 32];  % Coarse grid; ~1 A/voxel for 33 A box
numChannels = 6; % Si, O, Ca, Ag, P, Na

% Voxelize each structure
input3D = cell(numFiles, 1);
for i = 1:numFiles
    coords = atoms{i}(:, 2:4);  % Nx3 coordinates
    box = boxDims{i};           % 1x3 [Lx Ly Lz]
    
    % Compute min per dimension
    mins = min(coords, [], 1);  % 1x3 [minx miny minz]
    
    % Normalize coords to [0,1]^3
    normCoords = (coords - mins) ./ (box + eps);
    
    % Clamp to [0,1] for safety
    normCoords = max(0, min(1, normCoords));
    
    % Create 3D grid
    [Xg, Yg, Zg] = ndgrid(linspace(0,1,voxelSize(1)), ...
                      linspace(0,1,voxelSize(2)), ...
                      linspace(0,1,voxelSize(3)));

    idx = ceil(normCoords .* (voxelSize - 1)) + 1;
    numAtomTypes = 6;
    vol = zeros([voxelSize numAtomTypes]);
    for j = 1:size(idx,1)
        atomType = atoms{i}(j,1); % assuming this encodes 1=Si, 2=O, etc.
        if all(idx(j,:) >= 1 & idx(j,:) <= voxelSize)
            vol(idx(j,1), idx(j,2), idx(j,3), atomType) = vol(idx(j,1), idx(j,2), idx(j,3), atomType) + 1;
            vol = vol ./ max(vol(:));  % or cap at 1
        end
    end

    
    % Replace any remaining NaNs with 0 (empty space)
    vol(isnan(vol)) = 0;
    input3D{i} = vol;     % Store as 3D matrix for batching
end

% Train/test split (first 7 train, last 1 test)
trainIdx = 1:6;
testIdx = 7;
numTrain = numel(trainIdx);

%% Prepare 3D data (Height x Width x Depth x Channels x Samples)
numChannels = size(input3D{1}, 4);
numTrain = numel(trainIdx);
sz = size(input3D{1});  % [H, W, D, C]

XTrain = zeros([sz numTrain], 'like', input3D{1});

for i = 1:numTrain
    XTrain(:,:,:,:,i) = input3D{trainIdx(i)};
end


YTrain = zeros(numTrain, 25);
for i = 1:numTrain
    YTrain(i,:) = target{trainIdx(i)};
end

numTest = numel(testIdx);
XTest = zeros([sz numTest], 'like', input3D{1});

for i = 1:numTest
    XTest(:,:,:,:,i) = input3D{testIdx(i)};
end


YTest = target{testIdx};

%% After voxelization loop, add augmentation function
function augmentedVol = augment3DVolume(vol, numAug)
    numChannels = size(vol, 4);  % e.g., 6 for atom types
    volSize3D = size(vol, 1:3);

    if ~license('test', 'Image_Toolbox')
        warning('Image Processing Toolbox not available. Skipping rotation; using noise only.');
        augmentedVol = zeros([volSize3D numChannels 1 numAug]);
        for k = 1:numAug
            noisyVol = vol + randn(size(vol)) * 0.05;
            noisyVol = max(0, min(1, noisyVol));
            augmentedVol(:,:,:,:,1,k) = noisyVol;
        end
        return;
    end

    augmentedVol = zeros([volSize3D numChannels numAug], 'like', vol);


    for k = 1:numAug
        % Random rotation angles
        thetaX = (rand - 0.5) * 60 * pi / 180;
        thetaY = (rand - 0.5) * 60 * pi / 180;
        thetaZ = (rand - 0.5) * 60 * pi / 180;

        R = eul2rotm([thetaX thetaY thetaZ], 'ZYX');
        T = eye(4);
        T(1:3,1:3) = R;
        tform = affine3d(T);
        tform.T(4,1:3) = (rand(1,3)-0.5)*0.1;  % small translation


        % Create the reference frame for 3D warping
        ref = imref3d(volSize3D);

        % Apply same rotation to all channels
        warpedVol = zeros(size(vol));
        for c = 1:numChannels
            warpedVol(:,:,:,c) = imwarp(vol(:,:,:,c), tform, ...
                'OutputView', ref, 'interp', 'nearest');
        end

        % Add Gaussian noise
        noisyVol = warpedVol + randn(size(warpedVol)) * 0.05;
        noisyVol = max(0, min(1, noisyVol));

        augmentedVol(:,:,:,:,k) = noisyVol;

    end
end

% In main loop: Augment each training sample (e.g., 2x per sample → 14 effective samples)
augFactor = 2;
XTrainAug = [];
YTrainAug = [];
for i = 1:numTrain
    augVols = augment3DVolume(input3D{trainIdx(i)}, augFactor);
    XTrainAug = cat(5, XTrainAug, augVols);  % Stack along samples dim
    YTrainAug = [YTrainAug; repmat(YTrain(i,:), augFactor, 1)];  % Repeat labels
end
XTrain = XTrainAug;  % Replace original
YTrain = YTrainAug;
numTrain = size(XTrain, 5);  % Update count

%% Define 3D CNN architecture
layers = [
    image3dInputLayer([voxelSize numChannels], 'Normalization', 'zscore')

    % Block 1: Coarse
    convolution3dLayer([3 3 3], 8, 'Padding', 'same', 'Name', 'conv1', 'WeightL2Factor', 1e-3)
    % batchNormalizationLayer('Name', 'bn1')
    reluLayer('Name', 'relu1')
    % maxPooling3dLayer([2 2 2], 'Stride', 2, 'Name', 'pool1')

    % Block 2: Mid (removed Block 3/4 for simplicity)
    convolution3dLayer([3 3 3], 16, 'Padding', 'same', 'Name', 'conv2', 'WeightL2Factor', 1e-3)
    % batchNormalizationLayer('Name', 'bn2')
    reluLayer('Name', 'relu2')
    % dropoutLayer(0.5, 'Name', 'drop1')  % Increased
    % globalAveragePooling3dLayer('Name', 'gap')

    fullyConnectedLayer(64, 'Name', 'fc1')  % Smaller
    reluLayer('Name', 'relu_fc1')
    % dropoutLayer(0.4, 'Name', 'drop2')
    fullyConnectedLayer(25, 'Name', 'fc_out')
    regressionLayer('Name', 'output')
];

lgraph = layerGraph(layers);
figure; plot(lgraph);
exportgraphics(gcf, '3D_architecture.png', 'Resolution', 300);

%% Training options (tweaked for 3D: smaller batch, more epochs)
options = trainingOptions('adam', ...
    'MaxEpochs', 500, ...
    'MiniBatchSize', min(4, numTrain), ... % Adapt to data size
    'InitialLearnRate', 5e-5, ...
    'ValidationData', {XTest, YTest}, ...
    'ValidationFrequency', 10, ...
    'Plots', 'training-progress', ...
    'ExecutionEnvironment', 'cpu', ... % Or 'gpu' if available
    'Shuffle', 'every-epoch', ...
    'Verbose', false, ...
    'L2Regularization', 1e-4); % Extra reg for 3D

%% Train and evaluate
net = trainNetwork(XTrain, YTrain, layers, options);

YPred = predict(net, XTest, 'ExecutionEnvironment', 'cpu');

mseError = mean((YTest - YPred).^2);
SStot = sum((YTest - mean(YTest)).^2);
SSres = sum((YTest - YPred).^2);
R2 = 1 - SSres / SStot;
R = corrcoef(YTest, YPred);
corrCoeff = R(1,2);

fprintf('Test MSE: %.4f\n', mseError);
fprintf('Test R²: %.4f\n', R2);
fprintf('Correlation: %.4f\n', corrCoeff);

%% Plot results
figure; hold on; grid on;
title('3D CNN: Ring Size Distribution Prediction');
xlabel('Ring Size Number'); ylabel('Normalized Count');
plot(YPred, 'DisplayName', 'Prediction', 'LineWidth', 2);
plot(YTest, 'DisplayName', 'Actual', 'LineWidth', 2);
legend('Location', 'best');

msg = {sprintf('MSE: %.4f', mseError), sprintf('R²: %.4f', R2), sprintf('Corr: %.4f', corrCoeff)};
annotation('textbox', [0.65, 0.2, 0.3, 0.2], 'String', msg, 'FitBoxToText', 'on', ...
           'BackgroundColor', 'w', 'EdgeColor', 'k');

exportgraphics(gcf, 'result.png', 'Resolution', 300);
%% Voxel
% Suppose vol = input3D{1};  % example
vol = input3D{7};

% --- Visualize each atom type (channel) in 2x3 subplots ---
figure('Name', 'Voxel Visualization by Atom Type', 'Color', 'w');
numChannels = size(vol, 4);
numRows = 2;
numCols = 3;

% Define colors for up to 6 atom types
atomColors = [
    0 0 0;      % black (C)
    1 0 0;      % red (O)
    0 0 1;      % blue (N)
    1 1 0;      % yellow (Ag)
    0 1 0;      % green (H)
    1 0 1];     % magenta (Other)

% Optional: atom type labels
atomNames = {'Si', 'O', 'Ca', 'Ag', 'P', 'Na'};

for c = 1:numChannels
    subplot(numRows, numCols, c);
    hold on;
    
    thisVol = vol(:,:,:,c);  % extract one channel
    
    % Only plot if this atom type exists
    if any(thisVol(:))
        p = patch(isosurface(thisVol, 0.5));
        p.FaceColor = atomColors(c,:);
        p.EdgeColor = 'none';
    end
    
    % Plot style
    axis equal;
    view(3);
    camlight; lighting gouraud;
    title(['Atom Type: ' atomNames{c}], 'FontWeight', 'bold');
    hold off;
end

sgtitle('3D Voxel Visualization by Atom Type', 'FontSize', 14, 'FontWeight', 'bold');


exportgraphics(gcf, 'voxels.png', 'Resolution', 300);
%% Functions
% Modified XYZ function to return atoms and boxDims
function [atoms, boxDims] = XYZ(file_path)
    fid = fopen(file_path, 'r');
    n_atoms = str2double(fgetl(fid));
    fgetl(fid);  % Skip comment line
    atom_types = cell(n_atoms, 1);
    coordinates = zeros(n_atoms, 3);
    atoms = zeros(n_atoms, 4);
    for i = 1:n_atoms
        line = fgetl(fid);
        if ~ischar(line)
            error('Unexpected end of file at line %d', i+2);
        end
        data = split(line);
        if length(data) < 4
            error('Invalid format at line %d', i+2);
        end
        atom_types{i} = data{1};
        coordinates(i, :) = [str2double(data{2}), str2double(data{3}), str2double(data{4})];
    end
    fclose(fid);
    
    % Assign atom types to integer IDs
    for i = 1:length(atom_types)
        if strcmp(atom_types{i}, 'Si')==1
            atoms(i, :) = [1, coordinates(i,1), coordinates(i,2), coordinates(i,3)];
        elseif strcmp(atom_types{i}, 'O')==1
            atoms(i, :) = [2, coordinates(i,1), coordinates(i,2), coordinates(i,3)];
        elseif strcmp(atom_types{i}, 'Ca')==1
            atoms(i, :) = [3, coordinates(i,1), coordinates(i,2), coordinates(i,3)];
        elseif strcmp(atom_types{i}, 'Ag')==1
            atoms(i, :) = [4, coordinates(i,1), coordinates(i,2), coordinates(i,3)];
        elseif strcmp(atom_types{i}, 'P')==1
            atoms(i, :) = [5, coordinates(i,1), coordinates(i,2), coordinates(i,3)];
        elseif strcmp(atom_types{i}, 'Na')==1
            atoms(i, :) = [6, coordinates(i,1), coordinates(i,2), coordinates(i,3)];
        else
            atoms(i, :) = [0, coordinates(i,1), coordinates(i,2), coordinates(i,3)];  % Unknown type
        end
    end
        
    % Estimate box dimensions from coordinate ranges
    x_min = min(coordinates(:,1));
    x_max = max(coordinates(:,1));
    y_min = min(coordinates(:,2));
    y_max = max(coordinates(:,2));
    z_min = min(coordinates(:,3));
    z_max = max(coordinates(:,3));
    Lx = x_max - x_min;
    Ly = y_max - y_min;
    Lz = z_max - z_min;
    boxDims = [Lx, Ly, Lz];
    
    % Optional: Calculate fractions (not used in CNN but available)
    si_idx = strcmp(atom_types, 'Si');
    ca_idx = strcmp(atom_types, 'Ca');
    Ag_idx = strcmp(atom_types, 'Ag');
    o_idx = strcmp(atom_types, 'O');
    p_idx = strcmp(atom_types, 'P');
    na_idx = strcmp(atom_types, 'Na');
    
    index = [strcmp(atom_types, 'Si'), strcmp(atom_types, 'O'), strcmp(atom_types, 'Ca'), ...
             strcmp(atom_types, 'Ag'), strcmp(atom_types, 'P'), strcmp(atom_types, 'Na')];
        
    numTot = size(index,1);
    numSi = sum(index(:,1)); SiFrac = numSi/numTot;
    numO  = sum(index(:,2)); OFrac  = numO/numTot;
    numCa = sum(index(:,3)); CaFrac = numCa/numTot;
    numAg = sum(index(:,4)); AgFrac = numAg/numTot;
    numP = sum(index(:,5)); PFrac = numP/numTot;
    numNa = sum(index(:,6)); NaFrac = numNa/numTot;
    fractions = [SiFrac, OFrac, CaFrac, AgFrac, PFrac, NaFrac];
end