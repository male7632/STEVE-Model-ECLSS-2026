root = 'C:\Users\lemon\OneDrive\Documents\MATLAB\STEVE Modeling';

outDir = fullfile(root, 'Figures_For_Presentation');

if ~exist(outDir, 'dir')
    mkdir(outDir);
end

files = [dir(fullfile(root,'**','*.png')); ...
         dir(fullfile(root,'**','*.fig'))];

count = 0;

for i = 1:numel(files)
    source = fullfile(files(i).folder, files(i).name);

    % Avoid including previously collected figures
    if startsWith(files(i).folder, outDir)
        continue
    end

    % Give each figure a unique name based on its folder
    relativeFolder = erase(files(i).folder, [root filesep]);
    prefix = regexprep(relativeFolder, '[\\/]', '__');

    destination = fullfile(outDir, ...
        [prefix '__' files(i).name]);

    copyfile(source, destination);
    count = count + 1;
end

zip(fullfile(root, 'STEVE_Original_Figures.zip'), outDir);

fprintf('Collected %d figures.\n', count);