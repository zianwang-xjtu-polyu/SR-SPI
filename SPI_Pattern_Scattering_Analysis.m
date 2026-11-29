%% 1. Parameters and data paths
close all;
clearvars;
clc;

patternNumber = 32;
timeIndex = 1:4;
analysisCropPosition = [500,245,600,600];
localROIPositions = [ ...
    60,60,128,128; ...
    270,270,128,128; ...
    470,470,128,128];
displayROIIndex = 2;
residualDisplayPercent = 99;
fontName = 'Times New Roman';
axesFontSize = 18;

scriptDirectory = fileparts(mfilename('fullpath'));
patternRecordDirectory = fullfile(scriptDirectory,'Scattering_Data', ...
    sprintf('Pattern_%d',patternNumber));

%% 2. Load the pattern, free-space reference and scattering photographs
originalPatternFile = fullfile(patternRecordDirectory, ...
    sprintf('%05d.png',patternNumber));
originalPattern = im2double(imread(originalPatternFile));
if size(originalPattern,3) == 3
    originalPattern = rgb2gray(originalPattern);
end

freeSpaceFile = fullfile(patternRecordDirectory,sprintf('%d.jpg',patternNumber));
freeSpaceFrame = im2double(imread(freeSpaceFile));
if size(freeSpaceFrame,3) == 3
    freeSpaceFrame = rgb2gray(freeSpaceFrame);
end

cropColumnStart = round(analysisCropPosition(1));
cropRowStart = round(analysisCropPosition(2));
cropWidth = round(analysisCropPosition(3));
cropHeight = round(analysisCropPosition(4));
cropColumns = cropColumnStart:(cropColumnStart+cropWidth-1);
cropRows = cropRowStart:(cropRowStart+cropHeight-1);
freeSpaceReference = freeSpaceFrame(cropRows,cropColumns);

numTimes = numel(timeIndex);
rawCroppedFrames = zeros(cropHeight,cropWidth,numTimes);
recordFiles = cell(numTimes,1);
for timeOrder = 1:numTimes
    recordFiles{timeOrder} = fullfile(patternRecordDirectory, ...
        sprintf('%d_%d.jpg',patternNumber,timeIndex(timeOrder)));
    currentFrame = im2double(imread(recordFiles{timeOrder}));
    if size(currentFrame,3) == 3
        currentFrame = rgb2gray(currentFrame);
    end
    rawCroppedFrames(:,:,timeOrder) = currentFrame(cropRows,cropColumns);
end

%% 3. Compute temporal residuals relative to the mean scattering frame
meanScatteringFrame = mean(rawCroppedFrames,3);
temporalResidualFrames = rawCroppedFrames-meanScatteringFrame;

%% 4. Display the pattern, reference and four scattering frames
overviewFigure = figure('Name','Pattern scattering overview','NumberTitle','off', ...
    'Color','w','Position',[40,80,1300,600]);
overviewLayout = tiledlayout(2,3, ...
    'TileSpacing','compact','Padding','compact');
overviewAxes = gobjects(2+numTimes,1);

overviewAxes(1) = nexttile(overviewLayout);
imshow(imadjust(mat2gray(originalPattern)),[]);

overviewAxes(2) = nexttile(overviewLayout);
imshow(freeSpaceReference,[]); hold on;
rectangle('Position',localROIPositions(displayROIIndex,:), ...
    'EdgeColor',[1,0,0],'LineWidth',2);

rawSorted = sort(rawCroppedFrames(:));
rawLowIndex = max(1,round(0.005*numel(rawSorted)));
rawHighIndex = min(numel(rawSorted), ...
    round(0.995*numel(rawSorted)));
rawDisplayLimits = [rawSorted(rawLowIndex),rawSorted(rawHighIndex)];

for timeOrder = 1:numTimes
    overviewAxes(2+timeOrder) = nexttile(overviewLayout);
    imshow(rawCroppedFrames(:,:,timeOrder),rawDisplayLimits);
end

set(findall(overviewFigure,'-property','FontName'), ...
    'FontName',fontName);
set(findall(overviewFigure,'Type','axes'), ...
    'FontSize',axesFontSize);

%% 5. Display the selected ROI and its temporal residuals
selectedROI = localROIPositions(displayROIIndex,:);
selectedColumns = selectedROI(1):(selectedROI(1)+selectedROI(3)-1);
selectedRows = selectedROI(2):(selectedROI(2)+selectedROI(4)-1);

localFigure = figure('Name','Local scattering','NumberTitle','off', ...
    'Color','w','Position',[60,80,1300,650]);
localLayout = tiledlayout(2,numTimes, ...
    'TileSpacing','compact','Padding','compact');
localImageAxes = gobjects(numTimes,1);
localResidualAxes = gobjects(numTimes,1);

localResidualFrames = temporalResidualFrames( ...
    selectedRows,selectedColumns,:);
localResidualSorted = sort(abs(localResidualFrames(:)));
localLimitIndex = max(1,min(numel(localResidualSorted), ...
    round(residualDisplayPercent/100*numel(localResidualSorted))));
localResidualLimit = max(localResidualSorted(localLimitIndex),eps);

for timeOrder = 1:numTimes
    currentAxes = nexttile(localLayout,timeOrder);
    localImageAxes(timeOrder) = currentAxes;
    imshow(rawCroppedFrames( ...
        selectedRows,selectedColumns,timeOrder),[]);
    colormap(currentAxes,gray(256));

    currentAxes = nexttile(localLayout,numTimes+timeOrder);
    localResidualAxes(timeOrder) = currentAxes;
    imagesc(localResidualFrames(:,:,timeOrder));
    axis image off;
    caxis([-localResidualLimit,localResidualLimit]);
    colormap(currentAxes,turbo(256));
end

localColorbar = colorbar(currentAxes);
localColorbar.Label.String = 'Residual (a.u.)';
localColorbar.FontName = fontName;
localColorbar.FontSize = axesFontSize;

set(findall(localFigure,'-property','FontName'), ...
    'FontName',fontName);
set(findall(localFigure,'Type','axes'), ...
    'FontSize',axesFontSize);

