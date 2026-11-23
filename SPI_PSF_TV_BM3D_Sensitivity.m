%% 1. Parameters and paths

close all;
clearvars;
clc;

N = 64;
numDirections = 3;
numPhases = 3;
phaseShift = [0,120,240]*pi/180;
modulationDepth = 1.0;

spectralShift = 24;
targetSize = N + 2*spectralShift;
finalSize = 224;
centerGain = 1.8;

wienerNSR = 2;
lucyIterations = 8;
psfAxis = -2:2;

gaussianOmegaValues = [1.5, 2.5, 3.5];
lambdaTVValues = [5e-2, 5e-3, 5e-4];
baselineOmega = 2.5;
baselineLambdaTV = 5e-4;

profileLocationOmega = 2.5;
profileLocationLambdaTV = 5e-4;

useSvdPreprocessing = true;
svdThreshold = 0.5;
svdRank = 8;
bm3dNoiseSigma = 100;
bm3dProfile = 'np';

horizontalProfileRow = 106;
horizontalProfileColumns = 56:88;
verticalProfileColumn = 123;
verticalProfileRows = 114:146;

fontName = 'Times New Roman';
omegaFormat = ['{\\it ' char(969) '}'];
axesFontSize = 18;
labelFontSize = 18;
legendFontSize = 18;
titleFontSize = 12;
titleFontWeight = 'normal';
axesLineWidth = 1;
curveLineWidth = 1.4;

IpColor = [0,0.63,0.94];
IsColor = [1,0.73,0];
IrColor = [0.988,0.161,0.118];
fourthColor = [0.54,0.20,0.78];
profileColors = [IpColor; IsColor; IrColor; fourthColor];

scriptDirectory = fileparts(mfilename('fullpath'));
dataDirectory = fullfile(scriptDirectory,'SR_data_11lp_mm');
bm3dDirectory = fullfile(scriptDirectory,'BM3D');
if ~isfolder(bm3dDirectory)
    bm3dDirectory = fullfile(fileparts(fileparts(fileparts(scriptDirectory))), ...
        'Spatiotemporal-SPI','BM3D-master');
end
if isfolder(bm3dDirectory)
    addpath(bm3dDirectory,'-begin');
end
assert(exist('BM3D','file') ~= 0, ...
    'Add the BM3D package to the MATLAB path or place it in the BM3D folder.');

%% 2. Load nine measured spectra
measuredSpectrum = complex(zeros(N,N,numDirections,numPhases));

for fileIndex = 1:numDirections*numPhases
    directionIndex = ceil(fileIndex/numPhases);
    phaseIndex = mod(fileIndex-1,numPhases) + 1;
    dataFile = fullfile(dataDirectory,sprintf('%d.mat',fileIndex));

    loadedData = load(dataFile,'O_Image_FFT_shift');

    measuredSpectrum(:,:,directionIndex,phaseIndex) = ...
        loadedData.O_Image_FFT_shift;
end

%% 3. Phase separation and spectrum fusion
mixingMatrix = [ ...
    1, modulationDepth/2*exp( 1i*phaseShift(1)), modulationDepth/2*exp(-1i*phaseShift(1));
    1, modulationDepth/2*exp( 1i*phaseShift(2)), modulationDepth/2*exp(-1i*phaseShift(2));
    1, modulationDepth/2*exp( 1i*phaseShift(3)), modulationDepth/2*exp(-1i*phaseShift(3))];
inverseMixingMatrix = inv(mixingMatrix);

separatedSpectrum = complex(zeros(N,N,numDirections,3));
for directionIndex = 1:numDirections
    for componentIndex = 1:3
        for phaseIndex = 1:numPhases
            separatedSpectrum(:,:,directionIndex,componentIndex) = ...
                separatedSpectrum(:,:,directionIndex,componentIndex) + ...
                inverseMixingMatrix(componentIndex,phaseIndex)* ...
                measuredSpectrum(:,:,directionIndex,phaseIndex);
        end

        currentSpectrum = ...
            separatedSpectrum(:,:,directionIndex,componentIndex);
        spectrumMinimum = min(currentSpectrum(:));
        spectrumMaximum = max(currentSpectrum(:));
        separatedSpectrum(:,:,directionIndex,componentIndex) = ...
            (currentSpectrum-spectrumMinimum)/ ...
            (spectrumMaximum-spectrumMinimum+eps);
    end
end

insertStart = (targetSize-N)/2 + 1;
insertIndex = insertStart:insertStart+N-1;
centerSpectrum = separatedSpectrum(:,:,3,1);

paddedComponent = complex(zeros(targetSize));
paddedComponent(insertIndex,insertIndex) = centerGain*centerSpectrum;
mergedSpectrum = paddedComponent;

sidebandDirection = [1,1,2,2,3,3];
sidebandComponent = [3,2,2,3,2,3];
sidebandGain = [1,1,1,1,1,1];
shiftTable = [ ...
     0,-spectralShift;
     0, spectralShift;
    21, spectralShift/2;
   -21,-spectralShift/2;
    21,-spectralShift/2;
   -21, spectralShift/2];

for sidebandIndex = 1:6
    paddedComponent = complex(zeros(targetSize));
    paddedComponent(insertIndex,insertIndex) = ...
        sidebandGain(sidebandIndex)* ...
        separatedSpectrum(:,:,sidebandDirection(sidebandIndex), ...
        sidebandComponent(sidebandIndex));
    shiftedComponent = circshift(paddedComponent, ...
        shiftTable(sidebandIndex,:));

    fillMask = (mergedSpectrum == 0) & (shiftedComponent ~= 0);
    mergedSpectrum(fillMask) = shiftedComponent(fillMask);
end

oversampledSpectrum = complex(zeros(finalSize));
finalInsertStart = (finalSize-targetSize)/2 + 1;
finalInsertIndex = finalInsertStart:finalInsertStart+targetSize-1;
oversampledSpectrum(finalInsertIndex,finalInsertIndex) = mergedSpectrum;
reconstructed224 = abs(ifft2(ifftshift(oversampledSpectrum)));
reconstructed224 = reconstructed224*(finalSize/targetSize)^2;

figure('Name','Fused reconstruction','Color','w');
imshow(imadjust(mat2gray(reconstructed224)),[]);
subplotAxes = gca;

%% 4. Sweep PSF width and TV weight
numOmega = numel(gaussianOmegaValues);
numLambda = numel(lambdaTVValues);
resultImages = zeros(finalSize,finalSize,numOmega,numLambda);
displayImages = zeros(size(resultImages));
psfStack = zeros(numel(psfAxis),numel(psfAxis),numOmega);

[psfX,psfY] = meshgrid(psfAxis,psfAxis);

profileLocationOmegaIndex = find(gaussianOmegaValues == profileLocationOmega,1);
profileLocationLambdaIndex = find(lambdaTVValues == profileLocationLambdaTV,1);
profileLocationInSweep = ~isempty(profileLocationOmegaIndex) && ...
    ~isempty(profileLocationLambdaIndex);
reconstructionOmegaValues = gaussianOmegaValues;
reconstructionLambdaValues = repmat({lambdaTVValues},1,numOmega);
if ~profileLocationInSweep
    reconstructionOmegaValues(end+1) = profileLocationOmega;
    reconstructionLambdaValues{end+1} = profileLocationLambdaTV;
end
for omegaIndex = 1:numel(reconstructionOmegaValues)
    isProfileLocationCase = omegaIndex > numOmega;
    currentOmega = reconstructionOmegaValues(omegaIndex);
    currentLambdaValues = reconstructionLambdaValues{omegaIndex};
    currentPSF = exp(-(psfX.^2+psfY.^2)/(2*currentOmega^2));
    currentPSF = currentPSF/sum(currentPSF(:));
    if ~isProfileLocationCase
        psfStack(:,:,omegaIndex) = currentPSF;
    end

    currentWienerImage = deconvwnr( ...
        reconstructed224,currentPSF,wienerNSR);

    for lambdaIndex = 1:numel(currentLambdaValues)
        currentLambdaTV = currentLambdaValues(lambdaIndex);
        currentEstimate = SPI_RL_TV(currentWienerImage,currentPSF, ...
            lucyIterations,currentLambdaTV);

        currentResult = max(real(currentEstimate),0);
        currentResult = currentResult/(max(currentResult(:))+eps);

        currentDisplayImage = imadjust(currentResult);
        if isProfileLocationCase
            profileLocationRlResult = currentResult;
            profileLocationRlDisplayImage = currentDisplayImage;
        else
            resultImages(:,:,omegaIndex,lambdaIndex) = currentResult;
            displayImages(:,:,omegaIndex,lambdaIndex) = currentDisplayImage;
        end
    end
end

%% 5. SVD preprocessing and BM3D denoising
bm3dImages = zeros(size(resultImages));
bm3dDisplayImages = zeros(size(resultImages));

for omegaIndex = 1:numel(reconstructionOmegaValues)
    isProfileLocationCase = omegaIndex > numOmega;
    currentLambdaValues = reconstructionLambdaValues{omegaIndex};
    for lambdaIndex = 1:numel(currentLambdaValues)
        if isProfileLocationCase
            bm3dInput = profileLocationRlResult;
            svdInput = profileLocationRlDisplayImage;
        else
            bm3dInput = resultImages(:,:,omegaIndex,lambdaIndex);
            svdInput = displayImages(:,:,omegaIndex,lambdaIndex);
        end
        if useSvdPreprocessing
            bm3dInput = svdInput;
            bm3dInput(bm3dInput < svdThreshold) = 0;
            [svdU,svdS,svdV] = svd(bm3dInput,'econ');
            retainedRank = min(svdRank,size(svdS,1));
            bm3dInput = svdU(:,1:retainedRank)* ...
                svdS(1:retainedRank,1:retainedRank)*svdV(:,1:retainedRank)';
            bm3dInput = max(bm3dInput,0);
            bm3dInput = bm3dInput/(max(bm3dInput(:))+eps);
        end

        [~,currentBm3dImage] = BM3D(1,bm3dInput,bm3dNoiseSigma,bm3dProfile,0);
        currentBm3dImage = min(max(real(currentBm3dImage),0),1);
        currentBm3dDisplayImage = imadjust(mat2gray(currentBm3dImage));
        if isProfileLocationCase
            profileLocationImage = currentBm3dDisplayImage;
        else
            bm3dImages(:,:,omegaIndex,lambdaIndex) = currentBm3dImage;
            bm3dDisplayImages(:,:,omegaIndex,lambdaIndex) = currentBm3dDisplayImage;
        end
    end
end

if profileLocationInSweep
    profileLocationImage = bm3dDisplayImages(:,:,profileLocationOmegaIndex,profileLocationLambdaIndex);
end

%% 6. Compare parameter combinations
jointFigure = figure('Name','PSF-TV-BM3D sensitivity', ...
    'Color','w','Units','pixels','Position',[50,50,800,600]);
jointLayout = tiledlayout(numOmega,numLambda, ...
    'TileSpacing','compact','Padding','compact');

for omegaIndex = 1:numOmega
    for lambdaIndex = 1:numLambda
        currentAxes = nexttile(jointLayout);
        imshow(bm3dDisplayImages(:,:,omegaIndex,lambdaIndex),[0,1]);
        if lambdaTVValues(lambdaIndex) == 0
            lambdaText = '0';
        else
            lambdaText = sprintf('%.0e',lambdaTVValues(lambdaIndex));
        end
        title(currentAxes,sprintf([omegaFormat ' = %.1f, \\lambda = %s'], ...
            gaussianOmegaValues(omegaIndex),lambdaText),'Interpreter','tex');
        subplotAxes(end+1) = currentAxes;
    end
end

%% 7. Metrics relative to the baseline
[~,baselineOmegaIndex] = min(abs( ...
    gaussianOmegaValues-baselineOmega));
[~,baselineLambdaIndex] = min(abs( ...
    lambdaTVValues-baselineLambdaTV));
baselineImage = bm3dImages(:,:,baselineOmegaIndex,baselineLambdaIndex);

numResults = numOmega*numLambda;
omegaColumn = zeros(numResults,1);
lambdaColumn = zeros(numResults,1);
ssimColumn = zeros(numResults,1);
correlationColumn = zeros(numResults,1);
relativeL2Column = zeros(numResults,1);
meanGradientColumn = zeros(numResults,1);
totalVariationColumn = zeros(numResults,1);
horizontalContrastColumn = zeros(numResults,1);
verticalContrastColumn = zeros(numResults,1);

resultIndex = 0;
for omegaIndex = 1:numOmega
    for lambdaIndex = 1:numLambda
        resultIndex = resultIndex + 1;
        currentImage = bm3dImages(:,:,omegaIndex,lambdaIndex);
        [gradientX,gradientY] = gradient(currentImage);
        gradientMagnitude = hypot(gradientX,gradientY);
        horizontalProfile = currentImage( ...
            horizontalProfileRow,horizontalProfileColumns);
        verticalProfile = currentImage( ...
            verticalProfileRows,verticalProfileColumn);

        horizontalMaximum = max(horizontalProfile);
        horizontalMinimum = min(horizontalProfile);
        verticalMaximum = max(verticalProfile);
        verticalMinimum = min(verticalProfile);

        omegaColumn(resultIndex) = gaussianOmegaValues(omegaIndex);
        lambdaColumn(resultIndex) = lambdaTVValues(lambdaIndex);
        ssimColumn(resultIndex) = ssim(currentImage,baselineImage, ...
            'DynamicRange',1);
        correlationColumn(resultIndex) = ...
            corr2(currentImage,baselineImage);
        relativeL2Column(resultIndex) = ...
            norm(currentImage(:)-baselineImage(:))/ ...
            (norm(baselineImage(:))+eps);
        meanGradientColumn(resultIndex) = mean(gradientMagnitude(:));
        totalVariationColumn(resultIndex) = sum(gradientMagnitude(:));
        horizontalContrastColumn(resultIndex) = ...
            (horizontalMaximum-horizontalMinimum)/ ...
            (horizontalMaximum+horizontalMinimum+eps);
        verticalContrastColumn(resultIndex) = ...
            (verticalMaximum-verticalMinimum)/ ...
            (verticalMaximum+verticalMinimum+eps);
    end
end

sensitivityTable = table(omegaColumn,lambdaColumn,ssimColumn, ...
    correlationColumn,relativeL2Column,meanGradientColumn, ...
    totalVariationColumn,horizontalContrastColumn, ...
    verticalContrastColumn, ...
    'VariableNames',{'GaussianOmega','LambdaTV','SSIM_vs_baseline', ...
    'Correlation_vs_baseline','RelativeL2_vs_baseline', ...
    'MeanGradient','TotalVariation','HorizontalProfileContrast', ...
    'VerticalProfileContrast'});
disp(sensitivityTable);

%% 8. Horizontal and vertical profiles
profileFigure = figure('Name','PSF-TV-BM3D profiles', ...
    'Color','w','Units','pixels','Position',[50,50,1250,700]);
profileLayout = tiledlayout(2,2, ...
    'TileSpacing','compact','Padding','compact');

omegaLegendFormat = [omegaFormat ' = %.1f'];
omegaLegend = arrayfun(@(value) sprintf(omegaLegendFormat,value), ...
    gaussianOmegaValues,'UniformOutput',false);
lambdaLegend = cell(1,numLambda);
for lambdaIndex = 1:numLambda
    if lambdaTVValues(lambdaIndex) == 0
        lambdaLegend{lambdaIndex} = '\lambda = 0';
    else
        exponentValue = floor(log10(abs(lambdaTVValues(lambdaIndex))));
        coefficientValue = lambdaTVValues(lambdaIndex)/(10^exponentValue);
        lambdaLegend{lambdaIndex} = sprintf('\\lambda = %g\\times10^{%d}', ...
            coefficientValue,exponentValue);
    end
end

horizontalPsfAxes = nexttile(profileLayout); hold(horizontalPsfAxes,'on');
horizontalPsfLines = gobjects(1,numOmega);
for omegaIndex = 1:numOmega
    horizontalPsfLines(omegaIndex) = plot(horizontalPsfAxes, ...
        0:numel(horizontalProfileColumns)-1, ...
        bm3dDisplayImages(horizontalProfileRow,horizontalProfileColumns, ...
        omegaIndex,baselineLambdaIndex), ...
        'Color',profileColors(omegaIndex,:),'LineWidth',curveLineWidth);
end
grid(horizontalPsfAxes,'on'); box(horizontalPsfAxes,'on');
ylim(horizontalPsfAxes,[0,1]);
xlim(horizontalPsfAxes,[0,numel(horizontalProfileColumns)-1]);
xlabel(horizontalPsfAxes,'Horizontal pixels');
ylabel(horizontalPsfAxes,'Intensity');
legend(horizontalPsfAxes,horizontalPsfLines,omegaLegend, ...
    'Location','northoutside','Orientation','horizontal', ...
    'NumColumns',numel(omegaLegend),'Box','off','Interpreter','tex', ...
    'FontName',fontName,'FontSize',legendFontSize);

verticalPsfAxes = nexttile(profileLayout); hold(verticalPsfAxes,'on');
verticalPsfLines = gobjects(1,numOmega);
for omegaIndex = 1:numOmega
    verticalPsfLines(omegaIndex) = plot(verticalPsfAxes, ...
        0:numel(verticalProfileRows)-1, ...
        bm3dDisplayImages(verticalProfileRows,verticalProfileColumn, ...
        omegaIndex,baselineLambdaIndex), ...
        'Color',profileColors(omegaIndex,:),'LineWidth',curveLineWidth);
end
grid(verticalPsfAxes,'on'); box(verticalPsfAxes,'on');
ylim(verticalPsfAxes,[0,1]);
xlim(verticalPsfAxes,[0,numel(verticalProfileRows)-1]);
xlabel(verticalPsfAxes,'Vertical pixels');
ylabel(verticalPsfAxes,'Intensity');
legend(verticalPsfAxes,verticalPsfLines,omegaLegend, ...
    'Location','northoutside','Orientation','horizontal', ...
    'NumColumns',numel(omegaLegend),'Box','off','Interpreter','tex', ...
    'FontName',fontName,'FontSize',legendFontSize);

horizontalTvAxes = nexttile(profileLayout); hold(horizontalTvAxes,'on');
horizontalTvLines = gobjects(1,numLambda);
for lambdaIndex = 1:numLambda
    horizontalTvLines(lambdaIndex) = plot(horizontalTvAxes, ...
        0:numel(horizontalProfileColumns)-1, ...
        bm3dDisplayImages(horizontalProfileRow,horizontalProfileColumns, ...
        baselineOmegaIndex,lambdaIndex), ...
        'Color',profileColors(lambdaIndex,:),'LineWidth',curveLineWidth);
end
grid(horizontalTvAxes,'on'); box(horizontalTvAxes,'on');
ylim(horizontalTvAxes,[0,1]);
xlim(horizontalTvAxes,[0,numel(horizontalProfileColumns)-1]);
xlabel(horizontalTvAxes,'Horizontal pixels');
ylabel(horizontalTvAxes,'Intensity');
legend(horizontalTvAxes,horizontalTvLines,lambdaLegend, ...
    'Location','northoutside','Orientation','horizontal', ...
    'NumColumns',numel(lambdaLegend),'Box','off','Interpreter','tex', ...
    'FontName',fontName,'FontSize',legendFontSize);

verticalTvAxes = nexttile(profileLayout); hold(verticalTvAxes,'on');
verticalTvLines = gobjects(1,numLambda);
for lambdaIndex = 1:numLambda
    verticalTvLines(lambdaIndex) = plot(verticalTvAxes, ...
        0:numel(verticalProfileRows)-1, ...
        bm3dDisplayImages(verticalProfileRows,verticalProfileColumn, ...
        baselineOmegaIndex,lambdaIndex), ...
        'Color',profileColors(lambdaIndex,:),'LineWidth',curveLineWidth);
end
grid(verticalTvAxes,'on'); box(verticalTvAxes,'on');
ylim(verticalTvAxes,[0,1]);
xlim(verticalTvAxes,[0,numel(verticalProfileRows)-1]);
xlabel(verticalTvAxes,'Vertical pixels');
ylabel(verticalTvAxes,'Intensity');
legend(verticalTvAxes,verticalTvLines,lambdaLegend, ...
    'Location','northoutside','Orientation','horizontal', ...
    'NumColumns',numel(lambdaLegend),'Box','off','Interpreter','tex', ...
    'FontName',fontName,'FontSize',legendFontSize);

%% 9. Profile locations
profileLocationFigure = figure('Name','BM3D profile locations', ...
    'Color','w','Units','pixels','Position',[100,100,560,600]);
profileLocationLayout = tiledlayout(profileLocationFigure,1,1, ...
    'TileSpacing','compact','Padding','compact');
profileLocationAxes = nexttile(profileLocationLayout);
imshow(profileLocationImage,[0,1],'Parent',profileLocationAxes);
hold(profileLocationAxes,'on');

plot(profileLocationAxes,horizontalProfileColumns([1,end]), ...
    [horizontalProfileRow,horizontalProfileRow],'r-','LineWidth',2);
plot(profileLocationAxes,[verticalProfileColumn,verticalProfileColumn], ...
    verticalProfileRows([1,end]),'g-','LineWidth',2);
hold(profileLocationAxes,'off');

title(profileLocationAxes,sprintf([omegaFormat ' = %.1f, \\lambda = %.0e'], ...
    profileLocationOmega,profileLocationLambdaTV), ...
    'Interpreter','tex');

%% 10. Figure formatting
subplotAxes = [subplotAxes,horizontalPsfAxes,verticalPsfAxes, ...
    horizontalTvAxes,verticalTvAxes,profileLocationAxes];

set(subplotAxes,'FontName',fontName,'FontSize',axesFontSize,'LineWidth',axesLineWidth);
for subplotIndex = 1:numel(subplotAxes)
    currentAxes = subplotAxes(subplotIndex);
    set([currentAxes.XLabel,currentAxes.YLabel],'FontName',fontName,'FontSize',labelFontSize);
    set(currentAxes.Title,'FontName',fontName,'FontSize',titleFontSize,'FontWeight',titleFontWeight);
end
