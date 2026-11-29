%% 1. Parameters and data paths
close all;
clearvars;
clc;

N = 64;
numSamples = N^2*4;
lowFrequencyBinsToSuppress = 10;
useDualChannelNormalization = true;
enableAdditiveBackgroundRemoval = true;
additiveBackgroundWindowSamples = 257;
applyContrastAdjustment = true;
fontName = 'Times New Roman';
axesFontSize = 20;
legendFontSize = 24;
curveLineWidth = 1.5;

IpColor = [0,0.63,0.94];
IsColor = [1,0.73,0];
IrColor = [0.988,0.161,0.118];
conditionNames = {'Free','Before','After','Both'};
numConditions = numel(conditionNames);

scriptDirectory = fileparts(mfilename('fullpath'));
dataDirectory = fullfile(scriptDirectory,'Scattering_Data','SPI_Comparison');
encodingFile = fullfile(scriptDirectory,'SPI_Encoding.mat');
encodingData = load(encodingFile,'randomOrder');
randomOrder = double(encodingData.randomOrder(:));

%% 2. Load four pairs of raw MAT measurements
I1RawSignals = zeros(numSamples,numConditions);
I2RawSignals = zeros(numSamples,numConditions);
for conditionIndex = 1:numConditions
    conditionName = conditionNames{conditionIndex};
    channel1 = load(fullfile(dataDirectory,[conditionName,'_1.mat']),'data');
    channel2 = load(fullfile(dataDirectory,[conditionName,'_2.mat']),'data');
    I1Imported = double(channel1.data(:));
    I2Imported = double(channel2.data(:));
    I1RawSignals(:,conditionIndex) = I1Imported(1:numSamples);
    I2RawSignals(:,conditionIndex) = I2Imported(1:numSamples);
end

%% 3. Estimate and subtract the additive background
I1ProcessedSignals = I1RawSignals;
estimatedChannelGain = NaN(numConditions,1);
estimatedI1Background = zeros(numConditions,1);
backgroundFitResidualPercent = NaN(numConditions,1);

if enableAdditiveBackgroundRemoval
    backgroundWindow = min(additiveBackgroundWindowSamples,numSamples-1);
    if mod(backgroundWindow,2) == 0
        backgroundWindow = backgroundWindow-1;
    end
    backgroundWindow = max(backgroundWindow,5);
    backgroundMargin = floor(backgroundWindow/2);
    backgroundFitIndex = (backgroundMargin+1): ...
        (numSamples-backgroundMargin);

    for conditionIndex = 1:numConditions
        I1SlowEnvelope = smoothdata(I1RawSignals(:,conditionIndex), ...
            'movmedian',backgroundWindow);
        I1SlowEnvelope = smoothdata(I1SlowEnvelope, ...
            'movmean',backgroundWindow);
        I2SlowEnvelope = smoothdata(I2RawSignals(:,conditionIndex), ...
            'movmedian',backgroundWindow);
        I2SlowEnvelope = smoothdata(I2SlowEnvelope, ...
            'movmean',backgroundWindow);

        fitMatrix = [I2SlowEnvelope(backgroundFitIndex), ...
            ones(numel(backgroundFitIndex),1)];
        fitCoefficient = fitMatrix\I1SlowEnvelope(backgroundFitIndex);
        estimatedChannelGain(conditionIndex) = fitCoefficient(1);
        estimatedBackgroundRaw = fitCoefficient(2);

        maximumSafeBackground = max(0,0.99*min( ...
            I1RawSignals(:,conditionIndex)));
        if estimatedChannelGain(conditionIndex) <= 0
            warning('Nonpositive envelope gain for %s; background removal skipped.', ...
                conditionNames{conditionIndex});
            estimatedI1Background(conditionIndex) = 0;
        else
            estimatedI1Background(conditionIndex) = min(max( ...
                estimatedBackgroundRaw,0),maximumSafeBackground);
        end

        I1ProcessedSignals(:,conditionIndex) = ...
            I1RawSignals(:,conditionIndex)- ...
            estimatedI1Background(conditionIndex);

        fittedEnvelope = estimatedChannelGain(conditionIndex)* ...
            I2SlowEnvelope+estimatedBackgroundRaw;
        fitResidual = I1SlowEnvelope(backgroundFitIndex)- ...
            fittedEnvelope(backgroundFitIndex);
        backgroundFitResidualPercent(conditionIndex) = ...
            100*sqrt(mean(fitResidual.^2))/max(median( ...
            I1SlowEnvelope(backgroundFitIndex)),eps);
    end
end

%% 4. Normalize both channels, demodulate and decode the image
normalizedI1Signals = zeros(numSamples,numConditions);
normalizedI2Signals = zeros(numSamples,numConditions);
dualPolarizationSignals = zeros(numSamples,numConditions);
I1DemodulatedSpectra = zeros(numSamples,numConditions);
dualPolarizationSpectra = zeros(numSamples,numConditions);
reconstructedImages = zeros(N,N,numConditions);
displayImages = zeros(N,N,numConditions);

for conditionIndex = 1:numConditions
    normalizedI1Signals(:,conditionIndex) = ...
        I1ProcessedSignals(:,conditionIndex)/max(abs( ...
        I1ProcessedSignals(:,conditionIndex)));
    normalizedI2Signals(:,conditionIndex) = ...
        I2RawSignals(:,conditionIndex)/max(abs( ...
        I2RawSignals(:,conditionIndex)));

    referenceFloor = max(1e-12,0.01*median(abs( ...
        normalizedI2Signals(:,conditionIndex))));
    I2Safe = normalizedI2Signals(:,conditionIndex);
    I2Safe(abs(I2Safe) < referenceFloor) = referenceFloor;
    dualPolarizationSignals(:,conditionIndex) = ...
        normalizedI1Signals(:,conditionIndex)./I2Safe;

    I1DemodulatedSignal = normalizedI1Signals(:,conditionIndex)- ...
        mean(normalizedI1Signals(:,conditionIndex));
    I1FFTAmplitude = abs(fft(I1DemodulatedSignal));
    I1FFTAmplitude(1:lowFrequencyBinsToSuppress) = 0;
    I1DemodulatedSpectra(:,conditionIndex) = I1FFTAmplitude/ ...
        (max(I1FFTAmplitude)+eps);

    dualDemodulatedSignal = dualPolarizationSignals(:,conditionIndex)- ...
        mean(dualPolarizationSignals(:,conditionIndex));
    dualFFTAmplitude = abs(fft(dualDemodulatedSignal));
    dualFFTAmplitude(1:lowFrequencyBinsToSuppress) = 0;
    dualPolarizationSpectra(:,conditionIndex) = dualFFTAmplitude/ ...
        (max(dualFFTAmplitude)+eps);

    if useDualChannelNormalization
        reconstructionSpectrum = ...
            dualPolarizationSpectra(:,conditionIndex);
    else
        reconstructionSpectrum = ...
            I1DemodulatedSpectra(:,conditionIndex);
    end

    reconstructedVector = zeros(N^2,1);
    for encodingIndex = 1:N^2
        pixelIndex = randomOrder(encodingIndex);
        reconstructedVector(pixelIndex) = ...
            reconstructionSpectrum(encodingIndex+1);
    end

    currentImage = reshape(reconstructedVector,N,N);
    currentImage = rot90(currentImage,2);
    currentImage = (currentImage-min(currentImage(:)))/ ...
        (max(currentImage(:))-min(currentImage(:))+eps);
    reconstructedImages(:,:,conditionIndex) = currentImage;

    if applyContrastAdjustment
        displayImages(:,:,conditionIndex) = imadjust(currentImage);
    else
        displayImages(:,:,conditionIndex) = currentImage;
    end
end

%% 5. Compare raw and corrected intensity sequences
signalFigure = figure('Name','Dual-channel correction','NumberTitle','off', ...
    'Color','w','Position',[40,180,1450,430]);
signalLayout = tiledlayout(1,numConditions, ...
    'TileSpacing','compact','Padding','compact');
signalAxes = gobjects(numConditions,1);

for conditionIndex = 1:numConditions
    correctedSignalForDisplay = ...
        dualPolarizationSignals(:,conditionIndex)/ ...
        (max(abs(dualPolarizationSignals(:,conditionIndex)))+eps);

    signalAxes(conditionIndex) = nexttile(signalLayout);
    plot(normalizedI1Signals(:,conditionIndex), ...
        'Color',IpColor,'LineWidth',curveLineWidth); hold on;
    plot(normalizedI2Signals(:,conditionIndex), ...
        'Color',IsColor,'LineWidth',curveLineWidth);
    plot(correctedSignalForDisplay,'Color',IrColor, ...
        'LineWidth',curveLineWidth);
    xlim([1,numSamples]); grid on;
    xlabel('Sample index'); ylabel('Normalized intensity');
    legend({'{\it Iₚ}','{\it Iₛ}','{\it Iᵣ}'}, ...
        'Interpreter','tex','Location','northoutside', ...
        'Orientation','horizontal','Box','off', ...
        'FontSize',legendFontSize);
end

set(findall(signalFigure,'-property','FontName'), ...
    'FontName',fontName);
set(findall(signalFigure,'Type','axes'), ...
    'FontSize',axesFontSize,'LineWidth',1);

%% 6. Compare reconstructed images across scattering conditions
comparisonFigure = figure('Name','Scattering reconstruction','NumberTitle','off', ...
    'Color','w','Position',[60,180,1400,360]);
comparisonLayout = tiledlayout(1,numConditions, ...
    'TileSpacing','compact','Padding','compact');
comparisonAxes = gobjects(numConditions,1);

for conditionIndex = 1:numConditions
    comparisonAxes(conditionIndex) = nexttile(comparisonLayout);
    imshow(displayImages(:,:,conditionIndex),[]);
end

set(findall(comparisonFigure,'-property','FontName'), ...
    'FontName',fontName);
set(findall(comparisonFigure,'Type','axes'), ...
    'FontSize',axesFontSize,'LineWidth',1);

