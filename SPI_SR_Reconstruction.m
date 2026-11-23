%% 1. Parameters and paths
close all;
clearvars;
clc;

N = 64;
numDirections = 3;
numPhases = 3;
phaseShift = [0,120,240]*pi/180;
modulationDepth = 1;
spectralShift = 24;
targetSize = N+2*spectralShift;
finalSize = 224;
centerGain = 1.8;

gaussianSigma = 2.5;
wienerNSR = 2;
lucyIterations = 8;
lambdaTV = 5e-4;
svdRank = 8;
svdThreshold = 0.5;
bm3dNoiseSigma = 100;
bm3dProfile = 'np';
spectrumDisplayFloorDb = -90;
fontName = 'Times New Roman';
fontSize = 12;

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

%% 2. Load and display nine measured spectra
measuredSpectrum = complex(zeros(N,N,numDirections,numPhases));
for fileIndex = 1:numDirections*numPhases
    directionIndex = ceil(fileIndex/numPhases);
    phaseIndex = mod(fileIndex-1,numPhases)+1;
    loadedData = load(fullfile(dataDirectory,sprintf('%d.mat',fileIndex)), ...
        'O_Image_FFT_shift');
    measuredSpectrum(:,:,directionIndex,phaseIndex) = loadedData.O_Image_FFT_shift;
end

figureHandles = gobjects(1,5);
figureHandles(1) = figure('Name','Measured spectra','NumberTitle','off', ...
    'Color','w','Position',[50,50,1000,600]);
inputLayout = tiledlayout(figureHandles(1),3,3, ...
    'TileSpacing','compact','Padding','compact');
phaseTitles = {'0','2\pi/3','4\pi/3'};
for directionIndex = 1:numDirections
    for phaseIndex = 1:numPhases
        inputAxes = nexttile(inputLayout);
        imshow(log1p(abs(measuredSpectrum(:,:,directionIndex,phaseIndex))), ...
            [],'Parent',inputAxes);
        colormap(inputAxes,parula(256));
        title(inputAxes,sprintf('D%d, %s',directionIndex,phaseTitles{phaseIndex}));
    end
end

%% 3. Separate the center band and two sidebands for each direction
mixingMatrix = [ones(numPhases,1), ...
    modulationDepth/2*exp(1i*phaseShift(:)), ...
    modulationDepth/2*exp(-1i*phaseShift(:))];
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
        currentSpectrum = separatedSpectrum(:,:,directionIndex,componentIndex);
        spectrumMinimum = min(currentSpectrum(:));
        spectrumMaximum = max(currentSpectrum(:));
        separatedSpectrum(:,:,directionIndex,componentIndex) = ...
            (currentSpectrum-spectrumMinimum)/(spectrumMaximum-spectrumMinimum);
    end
end

%% 4. Register seven components and fill only previously empty spectral bins
insertIndex = spectralShift+(1:N);
registeredSpectrum = complex(zeros(targetSize,targetSize,7));
registeredSpectrum(insertIndex,insertIndex,1) = ...
    centerGain*separatedSpectrum(:,:,3,1);
mergedSpectrum = registeredSpectrum(:,:,1);
sidebandDirection = [1,1,2,2,3,3];
sidebandComponent = [3,2,2,3,2,3];
shiftTable = [0,-spectralShift; 0,spectralShift; ...
    21,spectralShift/2; -21,-spectralShift/2; ...
    21,-spectralShift/2; -21,spectralShift/2];
for sidebandIndex = 1:6
    paddedComponent = complex(zeros(targetSize));
    paddedComponent(insertIndex,insertIndex) = ...
        separatedSpectrum(:,:,sidebandDirection(sidebandIndex), ...
        sidebandComponent(sidebandIndex));
    shiftedComponent = circshift(paddedComponent,shiftTable(sidebandIndex,:));
    registeredSpectrum(:,:,sidebandIndex+1) = shiftedComponent;
    fillMask = (mergedSpectrum == 0) & (shiftedComponent ~= 0);
    mergedSpectrum(fillMask) = shiftedComponent(fillMask);
end

spectrumReference = max(abs(registeredSpectrum(:)));
componentTitles = {'Center','D1, C3','D1, C2', ...
    'D2, C2','D2, C3','D3, C2','D3, C3'};
figureHandles(2) = figure('Name','Registered spectra','NumberTitle','off', ...
    'Color','w','Position',[50,50,1000,500]);
componentLayout = tiledlayout(figureHandles(2),2,4, ...
    'TileSpacing','compact','Padding','compact');
for componentIndex = 1:7
    componentAxes = nexttile(componentLayout);
    componentDb = 20*log10(abs(registeredSpectrum(:,:,componentIndex))/ ...
        (spectrumReference+eps)+eps);
    imagesc(componentAxes,componentDb,[spectrumDisplayFloorDb,0]);
    axis(componentAxes,'image');
    axis(componentAxes,'off');
    colormap(componentAxes,parula(256));
    title(componentAxes,componentTitles{componentIndex});
end
componentColorbar = colorbar(componentAxes,'Limits',[spectrumDisplayFloorDb,0], ...
    'Ticks',spectrumDisplayFloorDb:10:0);
componentColorbar.Layout.Tile = 'east';
componentColorbar.Label.String = 'Magnitude (dB)';

%% 5. Reconstruct the images and display the 112-by-112 profiles
reconstructed112 = abs(ifft2(ifftshift(mergedSpectrum)));
reconstructed112Display = imadjust(mat2gray(reconstructed112));
finalInsertIndex = (finalSize-targetSize)/2+(1:targetSize);
oversampledSpectrum = complex(zeros(finalSize));
oversampledSpectrum(finalInsertIndex,finalInsertIndex) = mergedSpectrum;
reconstructed224 = abs(ifft2(ifftshift(oversampledSpectrum)))* ...
    (finalSize/targetSize)^2;
reconstructed224Display = imadjust(mat2gray(reconstructed224));

horizontalProfileRow112 = 54;
horizontalProfileColumns112 = 28:45;
verticalProfileColumn112 = 62;
verticalProfileRows112 = 57:74;

horizontalProfile112 = reconstructed112Display( ...
    horizontalProfileRow112,horizontalProfileColumns112);
verticalProfile112 = reconstructed112Display( ...
    verticalProfileRows112,verticalProfileColumn112);
horizontalPixelAxis112 = 0:numel(horizontalProfile112)-1;
verticalPixelAxis112 = 0:numel(verticalProfile112)-1;

figureHandles(3) = figure('Name','Spectrum fusion and reconstruction', ...
    'NumberTitle','off','Color','w','Position',[50,50,1250,400]);
fusionLayout = tiledlayout(figureHandles(3),1,3, ...
    'TileSpacing','compact','Padding','compact');
fusionAxes = nexttile(fusionLayout);
mergedSpectrumDb = 20*log10(abs(mergedSpectrum)/(spectrumReference+eps)+eps);
imagesc(fusionAxes,mergedSpectrumDb,[spectrumDisplayFloorDb,0]);
axis(fusionAxes,'image');
axis(fusionAxes,'off');
colormap(fusionAxes,parula(256));
title(fusionAxes,'Merged spectrum');
fusionColorbar = colorbar(fusionAxes,'Limits',[spectrumDisplayFloorDb,0], ...
    'Ticks',spectrumDisplayFloorDb:10:0);
fusionColorbar.Label.String = 'Magnitude (dB)';
directAxes = nexttile(fusionLayout);
imshow(reconstructed112Display,[0,1],'Parent',directAxes);
hold(directAxes,'on');
plot(directAxes,horizontalProfileColumns112([1,end]), ...
    [horizontalProfileRow112,horizontalProfileRow112],'r-','LineWidth',1.5);
plot(directAxes,[verticalProfileColumn112,verticalProfileColumn112], ...
    verticalProfileRows112([1,end]),'g-','LineWidth',1.5);
title(directAxes,'Direct IFFT');
directProfileAxes = nexttile(fusionLayout);
plot(directProfileAxes,horizontalPixelAxis112,horizontalProfile112, ...
    'r-','LineWidth',1.5);
hold(directProfileAxes,'on');
plot(directProfileAxes,verticalPixelAxis112,verticalProfile112, ...
    'g-','LineWidth',1.5);
xlim(directProfileAxes,[0,max(horizontalPixelAxis112(end),verticalPixelAxis112(end))]);
ylim(directProfileAxes,[0,1]);
grid(directProfileAxes,'on');
xlabel(directProfileAxes,'Pixels');
ylabel(directProfileAxes,'Intensity');
title(directProfileAxes,'Profiles');
legend(directProfileAxes,{'Horizontal','Vertical'},'Location','best');

%% 6. Wiener-RL-TV deconvolution, SVD filtering and BM3D denoising
[psfX,psfY] = meshgrid(-2:2);
PSF = exp(-(psfX.^2+psfY.^2)/(2*gaussianSigma^2));
PSF = PSF/sum(PSF(:));
wienerImage = deconvwnr(reconstructed224,PSF,wienerNSR);
lucyImage = SPI_RL_TV(wienerImage,PSF,lucyIterations,lambdaTV);
lucyImage = max(real(lucyImage),0);
lucyImage = lucyImage/(max(lucyImage(:))+eps);
lucyImageDisplay = imadjust(lucyImage);
thresholdedImage = lucyImageDisplay;
thresholdedImage(thresholdedImage < svdThreshold) = 0;
[svdU,svdS,svdV] = svd(thresholdedImage,'econ');
lowRankImage = svdU(:,1:svdRank)*svdS(1:svdRank,1:svdRank)*svdV(:,1:svdRank)';
lowRankImage = max(real(lowRankImage),0);
lowRankImage = lowRankImage/(max(lowRankImage(:))+eps);
[~,bm3dImage] = BM3D(1,lowRankImage,bm3dNoiseSigma,bm3dProfile,0);
bm3dImage = min(max(real(bm3dImage),0),1);

methodImages = {reconstructed224Display,imadjust(mat2gray(lucyImage)), ...
    imadjust(mat2gray(lowRankImage)),imadjust(mat2gray(bm3dImage))};
methodTitles = {'224 interpolation','Wiener + RL-TV','SVD','BM3D'};
figureHandles(4) = figure('Name','Reconstruction results','NumberTitle','off', ...
    'Color','w','Position',[50,50,600,600]);
methodLayout = tiledlayout(figureHandles(4),2,2, ...
    'TileSpacing','compact','Padding','compact');
for methodIndex = 1:numel(methodImages)
    methodAxes = nexttile(methodLayout);
    imshow(methodImages{methodIndex},[0,1],'Parent',methodAxes);
    title(methodAxes,methodTitles{methodIndex});
end

%% 7. Compare the 224-by-224 horizontal and vertical profiles
horizontalProfileRow224 = 106;
horizontalProfileColumns224 = 56:88;
verticalProfileColumn224 = 123;
verticalProfileRows224 = 114:146;

profileImages = methodImages;
profileTitles = methodTitles;
horizontalProfiles = cell(1,4);
verticalProfiles = cell(1,4);
horizontalProfilePositions = cell(1,4);
verticalProfilePositions = cell(1,4);
for methodIndex = 1:numel(profileImages)
    currentImage = profileImages{methodIndex};
    horizontalProfiles{methodIndex} = ...
        currentImage(horizontalProfileRow224,horizontalProfileColumns224);
    verticalProfiles{methodIndex} = ...
        currentImage(verticalProfileRows224,verticalProfileColumn224);
    horizontalProfilePositions{methodIndex} = 0:numel(horizontalProfileColumns224)-1;
    verticalProfilePositions{methodIndex} = 0:numel(verticalProfileRows224)-1;
end

figureHandles(5) = figure('Name','Line profiles','NumberTitle','off', ...
    'Color','w','Position',[50,50,1000,400]);
profileLayout = tiledlayout(figureHandles(5),1,2, ...
    'TileSpacing','compact','Padding','compact');

horizontalAxes = nexttile(profileLayout);
hold(horizontalAxes,'on');
verticalAxes = nexttile(profileLayout);
hold(verticalAxes,'on');
profileColors = lines(5);
profileColors = profileColors(2:5,:);
profileStyles = {'--','-',':','-'};
for methodIndex = 1:numel(profileImages)
    plot(horizontalAxes,horizontalProfilePositions{methodIndex},horizontalProfiles{methodIndex}, ...
        profileStyles{methodIndex},'Color',profileColors(methodIndex,:), ...
        'LineWidth',1.5,'MarkerSize',3);
    plot(verticalAxes,verticalProfilePositions{methodIndex},verticalProfiles{methodIndex}, ...
        profileStyles{methodIndex},'Color',profileColors(methodIndex,:), ...
        'LineWidth',1.5,'MarkerSize',3);
end
xlim(horizontalAxes,[0,horizontalProfilePositions{end}(end)]);
xlim(verticalAxes,[0,verticalProfilePositions{end}(end)]);
for profileAxes = [horizontalAxes,verticalAxes]
    ylim(profileAxes,[0,1]);
    grid(profileAxes,'on');
    xlabel(profileAxes,'Pixels');
    ylabel(profileAxes,'Intensity');
end
title(horizontalAxes,'Horizontal');
title(verticalAxes,'Vertical');
profileLegend = legend(verticalAxes,profileTitles,'NumColumns',4,'FontSize',10);
profileLegend.Layout.Tile = 'south';

%% 8. Unify figure typography
set(findall(figureHandles,'-property','FontName'),'FontName',fontName);
set(findall(figureHandles,'Type','axes'),'FontSize',fontSize,'LineWidth',1, ...
    'TitleFontSizeMultiplier',1,'LabelFontSizeMultiplier',1);
set(findall(figureHandles,'Type','text'),'FontSize',fontSize,'FontWeight','normal');
set(findall(figureHandles,'Type','colorbar'),'FontSize',fontSize);