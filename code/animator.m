function animator(dataset, rings, periodicRings)

filename = 'Animation.gif';

NEM = ~cellfun('isempty', rings); % Non Empty Mask
NEI = find(NEM);                  % Non Empty Indices
rings_filtered = rings(NEM);

for i = 1:length(rings_filtered)
    for j = 1:length(rings_filtered{1,i})
        result{i}{j} = [rings_filtered{1,i}{j}];
    end
end

% Determine unique ring sizes
unique_sizes = unique(NEI);
num_unique = length(unique_sizes);

colors = hsv(num_unique);
size_to_color = containers.Map(unique_sizes, 1:num_unique);

% Plotting loop
for i = 1:length(rings_filtered)
    P = result{1, i};
    ring_size = NEI(i);
    
    color_index = size_to_color(ring_size);
    C = colors(color_index, :);

    for j = 1:length(P)
        pp = P{j};
        X = [dataset{pp, 2}];
        Y = [dataset{pp, 3}];
        Z = [dataset{pp, 4}];
        scatter3(X, Y, Z, 50, 'k', 'HandleVisibility', 'off')
        if j < length(P)
            patch(X, Y, Z, C, 'FaceAlpha', 0.25, 'HandleVisibility', 'off');
        else
            patch(X, Y, Z, C, 'FaceAlpha', 0.25, 'Displayname', sprintf('Ring size %d', NEI(i)/2));
        end
        drawnow

%         frame = getframe(gcf);
%         im = frame2im(frame);
%         [imind, cm] = rgb2ind(im, 256); % Convert to indexed image
% 
%         if i == 1
%             imwrite(imind, cm, filename, 'gif', 'LoopCount', inf, 'DelayTime', 0.05);
%         else
%             imwrite(imind, cm, filename, 'gif', 'WriteMode', 'append', 'DelayTime', 0.05);
%         end
    end
end


NEM = ~cellfun('isempty', periodicRings); % Non Empty Mask
NEI = find(NEM);                  % Non Empty Indices
rings_filteredPeriodic = periodicRings(NEM);

for i = 1:length(rings_filteredPeriodic)
    for j = 1:length(rings_filteredPeriodic{1,i})
        resultPeriodic{i}{j} = [rings_filteredPeriodic{1,i}{j}];
    end
end

% Determine unique ring sizes
unique_sizes = unique(NEI);
num_unique = length(unique_sizes);

% Plotting loop
for i = 1:length(rings_filteredPeriodic)
    P = resultPeriodic{1, i};
    ring_size = NEI(i);
    
    color_index = size_to_color(ring_size);
    C = colors(color_index, :);

    for j = 1:length(P)
        pp = P{j};
        X = [dataset{pp, 2}];
        Y = [dataset{pp, 3}];
        Z = [dataset{pp, 4}];
        scatter3(X, Y, Z, 50, 'k', 'HandleVisibility', 'off')
        patch(X, Y, Z, C, 'FaceAlpha', 0.25, 'HandleVisibility', 'off');
    end
end

end