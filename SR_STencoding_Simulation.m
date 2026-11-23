%% 1. Simulation parameters
close all;
clearvars;
clc;

N = 64;
numPixels = N^2;
numSamples = 4*numPixels;
frequencyBlockSize = 128;
randomSeed = 20261109;

numBarsPerGroup = 5;
linePairPeriodPixels = [6,5,4,3];
lineGroupOrientation = {'vertical','horizontal','vertical','horizontal'};
lineGroupCenterRC = round(N*[0.25,0.25; 0.25,0.75; 0.75,0.25; 0.75,0.75]);
lineGroupLength = 22;

otfRadius = N/4;
spatialFrequency = 0.25;
directionAngle = [0,60,120]*pi/180;
phaseShift = [0,120,240]*pi/180;
modulationDepth = 1;
scatteringStrength = 0.3;
scatteringCorrelationSigma = 1;
detectorNoiseStd = 0;
centerGain = 1;
spectrumDisplayFloorDb = -70;

rng(randomSeed,'twister');
numDirections = numel(directionAngle);
numPhases = numel(phaseShift);
numPatterns = numDirections*numPhases;
carrierShift = round(N*spatialFrequency* ...
    [sin(directionAngle(:)),cos(directionAngle(:))]);

%% 2. Original target and diffraction-limited image
objectImage = zeros(N);
for groupIndex = 1:numel(linePairPeriodPixels)
    period = linePairPeriodPixels(groupIndex);
    barWidth = floor(period/2);
    groupSpan = numBarsPerGroup*barWidth + ...
        (numBarsPerGroup-1)*(period-barWidth);
    centerRow = lineGroupCenterRC(groupIndex,1);
    centerColumn = lineGroupCenterRC(groupIndex,2);

    if strcmp(lineGroupOrientation{groupIndex},'vertical')
        rowStart = round(centerRow-(lineGroupLength-1)/2);
        rows = rowStart:rowStart+lineGroupLength-1;
        columnStart = round(centerColumn-(groupSpan-1)/2);
        for barIndex = 1:numBarsPerGroup
            firstColumn = columnStart+(barIndex-1)*period;
            objectImage(rows,firstColumn:firstColumn+barWidth-1) = 1;
        end
    else
        columnStart = round(centerColumn-(lineGroupLength-1)/2);
        columns = columnStart:columnStart+lineGroupLength-1;
        rowStart = round(centerRow-(groupSpan-1)/2);
        for barIndex = 1:numBarsPerGroup
            firstRow = rowStart+(barIndex-1)*period;
            objectImage(firstRow:firstRow+barWidth-1,columns) = 1;
        end
    end
end

frequencyAxis = -N/2:N/2-1;
[frequencyX,frequencyY] = meshgrid(frequencyAxis);
OTF = double(hypot(frequencyX,frequencyY) <= otfRadius);
objectSpectrum = fftshift(fft2(objectImage));
baselineImage = abs(ifft2(ifftshift(objectSpectrum.*OTF)));
baselineImage = baselineImage/max(baselineImage(:));

figure('Name','Target and diffraction-limited image','Color','w');
subplot(1,2,1);
imshow(objectImage,[0,1]);
title('Original target');
subplot(1,2,2);
imshow(baselineImage,[0,1]);
title('Diffraction-limited image');

%% 3. Nine structured-illumination patterns under scattering
[spaceX,spaceY] = meshgrid(-N/2:N/2-1);
patternStack = zeros(N,N,numPatterns);
for directionIndex = 1:numDirections
    carrier = (carrierShift(directionIndex,1)*spaceY + ...
        carrierShift(directionIndex,2)*spaceX)/N;
    for phaseIndex = 1:numPhases
        patternIndex = (directionIndex-1)*numPhases+phaseIndex;
        idealPattern = 1+modulationDepth*cos(2*pi*carrier+phaseShift(phaseIndex));
        scattering = imgaussfilt(randn(N),scatteringCorrelationSigma, ...
            'Padding','circular');
        scattering = scattering-mean(scattering(:));
        scattering = scattering/std(scattering(:));
        scatteredPattern = max(idealPattern+scatteringStrength*scattering,0);
        patternStack(:,:,patternIndex) = ...
            scatteredPattern*mean(idealPattern(:))/mean(scatteredPattern(:));
    end
end

figure('Name','Nine illumination patterns under scattering','Color','w');
patternDisplayMax = max(patternStack(:));
for patternIndex = 1:numPatterns
    subplot(numDirections,numPhases,patternIndex);
    imshow(patternStack(:,:,patternIndex),[0,patternDisplayMax]);
    directionIndex = ceil(patternIndex/numPhases);
    phaseIndex = mod(patternIndex-1,numPhases)+1;
    title(sprintf('Direction %d, phase %d deg', ...
        directionIndex,round(phaseShift(phaseIndex)*180/pi)));
end

%% 4. Random temporal encoding, dual-channel normalization and FFT decoding
frequencyTag = (1:numPixels).';
randomPixelOrder = randperm(numPixels);
tagAtPixel = zeros(numPixels,1);
tagAtPixel(randomPixelOrder) = frequencyTag;
patternedObject = objectImage(:).*reshape(patternStack,numPixels,numPatterns);
bucketPatterned = zeros(numPatterns,numSamples);
sampleIndex = 0:numSamples-1;

for firstPixel = 1:frequencyBlockSize:numPixels
    pixelIndex = firstPixel:min(firstPixel+frequencyBlockSize-1,numPixels);
    temporalCode = 0.5*(sin(2*pi* ...
        (tagAtPixel(pixelIndex)*sampleIndex)/numSamples)+1);
    bucketPatterned = bucketPatterned+ ...
        patternedObject(pixelIndex,:).'*temporalCode;
end

commonGain = exp(-5*sampleIndex/numSamples);
referenceLevel = sum(objectImage(:));
bucketPatterned = bucketPatterned.*commonGain;
bucketReference = referenceLevel*commonGain;
if detectorNoiseStd > 0
    bucketPatterned = bucketPatterned + ...
        detectorNoiseStd*mean(bucketPatterned,2).*randn(size(bucketPatterned));
    bucketReference = bucketReference + ...
        detectorNoiseStd*mean(bucketReference)*randn(size(bucketReference));
end
normalizedBucket = bucketPatterned./bucketReference;
normalizedFFT = fft(normalizedBucket-mean(normalizedBucket,2),[],2);
decodedObject = zeros(numPixels,numPatterns);
decodedObject(randomPixelOrder,:) = ...
    (4*referenceLevel/numSamples)*abs(normalizedFFT(:,frequencyTag+1)).';
decodedStack = reshape(decodedObject,N,N,numPatterns);

%% 5. Three-phase separation of the center band and two sidebands
phaseSpectrum = complex(zeros(N,N,numDirections,numPhases));
for directionIndex = 1:numDirections
    for phaseIndex = 1:numPhases
        patternIndex = (directionIndex-1)*numPhases+phaseIndex;
        phaseSpectrum(:,:,directionIndex,phaseIndex) = ...
            fftshift(fft2(decodedStack(:,:,patternIndex))).*OTF;
    end
end

mixingMatrix = [ones(numPhases,1), ...
    modulationDepth/2*exp(1i*phaseShift(:)), ...
    modulationDepth/2*exp(-1i*phaseShift(:))];
inverseMixingMatrix = mixingMatrix\eye(numPhases);
separatedSpectrum = complex(zeros(N,N,numDirections,3));
for directionIndex = 1:numDirections
    for componentIndex = 1:3
        for phaseIndex = 1:numPhases
            separatedSpectrum(:,:,directionIndex,componentIndex) = ...
                separatedSpectrum(:,:,directionIndex,componentIndex) + ...
                inverseMixingMatrix(componentIndex,phaseIndex)* ...
                phaseSpectrum(:,:,directionIndex,phaseIndex);
        end
    end
end

%% 6. Register seven spectral components and fill non-overlapping regions
spectralShift = max(abs(carrierShift(:)));
targetSize = N+2*spectralShift;
insertIndex = spectralShift+(1:N);
registeredSpectrum = complex(zeros(targetSize,targetSize,7));
registeredSpectrum(insertIndex,insertIndex,1) = ...
    centerGain*separatedSpectrum(:,:,3,1);
mergedSpectrum = registeredSpectrum(:,:,1);

sidebandDirection = [1,1,2,2,3,3];
sidebandComponent = [2,3,2,3,2,3];
shiftTable = zeros(6,2);
for sidebandIndex = 1:6
    directionIndex = sidebandDirection(sidebandIndex);
    componentIndex = sidebandComponent(sidebandIndex);
    shiftTable(sidebandIndex,:) = ...
        (2*componentIndex-5)*carrierShift(directionIndex,:);
    paddedComponent = complex(zeros(targetSize));
    paddedComponent(insertIndex,insertIndex) = ...
        separatedSpectrum(:,:,directionIndex,componentIndex);
    shiftedComponent = circshift(paddedComponent,shiftTable(sidebandIndex,:));
    registeredSpectrum(:,:,sidebandIndex+1) = shiftedComponent;
    fillMask = (mergedSpectrum == 0) & (shiftedComponent ~= 0);
    mergedSpectrum(fillMask) = shiftedComponent(fillMask);
end

figure('Name','Seven spectral components and combined spectrum', ...
    'Color','w','Position',[100,100,1200,620]);
spectrumLayout = tiledlayout(2,4,'TileSpacing','compact','Padding','compact');
spectrumReference = max(abs(registeredSpectrum(:)));
spectrumTitles = {'Center','Direction 1: -k','Direction 1: +k', ...
    'Direction 2: -k','Direction 2: +k', ...
    'Direction 3: -k','Direction 3: +k','Combined spectrum'};
for componentIndex = 1:8
    if componentIndex <= 7
        displaySpectrum = registeredSpectrum(:,:,componentIndex);
    else
        displaySpectrum = mergedSpectrum;
    end
    spectrumAxes = nexttile(spectrumLayout);
    imagesc(spectrumAxes,20*log10(abs(displaySpectrum)/spectrumReference+eps), ...
        [spectrumDisplayFloorDb,0]);
    axis(spectrumAxes,'image');
    axis(spectrumAxes,'off');
    title(spectrumAxes,spectrumTitles{componentIndex});
end
colormap(parula(256));
spectrumColorbar = colorbar(spectrumAxes);
spectrumColorbar.Layout.Tile = 'east';
spectrumColorbar.Label.String = 'Magnitude (dB)';

%% 7. Super-resolved reconstruction
superResolvedImage = abs(ifft2(ifftshift(mergedSpectrum)));
superResolvedImage = superResolvedImage/max(superResolvedImage(:));

figure('Name','Super-resolved result','Color','w','Position',[100,100,600,600]);
imshow(superResolvedImage,[0,1],'InitialMagnification','fit');
title('Super-resolved image');
