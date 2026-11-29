%% 1. Parameters and data paths
close all;
clearvars;
clc;

N = 64;
numSamples = 4*N^2;
samplingFrequency = numSamples;
lowFrequencyBinsToSuppress = 10;
directionDeg = 240;
phaseLabel = '4over3pi';
fontName = 'Times New Roman';
fontSize = 12;

scriptDirectory = fileparts(mfilename('fullpath'));
dataDirectory = fullfile(scriptDirectory,'SR_data_11lp_mm');
dataStem = sprintf('%ddeg_%s',directionDeg,phaseLabel);

%% 2. Load paired MAT measurements and the experimental encoding order
channel1 = load(fullfile(dataDirectory,[dataStem,'_1.mat']),'data');
channel2 = load(fullfile(dataDirectory,[dataStem,'_2.mat']),'data');
encoding = load(fullfile(scriptDirectory,'SPI_Encoding.mat'),'randomOrder');
randomOrder = double(encoding.randomOrder(:));

I1 = double(channel1.data(:));
I2 = double(channel2.data(:));
I1 = I1(1:numSamples);
I2 = I2(1:numSamples);
I1 = I1/max(abs(I1));
I2 = I2/max(abs(I2));

%% 3. Dual-channel normalization and FFT decoding
referenceFloor = max(1e-12,0.01*median(abs(I2)));
I2Safe = I2;
I2Safe(abs(I2Safe) < referenceFloor) = referenceFloor;
dualPolarizationRatio = I1./I2Safe;
demodulatedSignal = dualPolarizationRatio-mean(dualPolarizationRatio);
signalFFT = fft(demodulatedSignal);

power2 = abs(signalFFT);
power2(1:lowFrequencyBinsToSuppress) = 0;
power2 = power2/(max(power2)+eps);
frequencyAxis = (0:numSamples-1)*(samplingFrequency/numSamples);
ratioForDisplay = dualPolarizationRatio/(max(abs(dualPolarizationRatio))+eps);

%% 4. Random-order spatial reconstruction and image spectrum
pixelValues = zeros(N^2,1);
pixelValues(randomOrder) = power2(2:N^2+1);
reconstructed64 = rot90(reshape(pixelValues,N,N),2);
reconstructed64 = (reconstructed64-min(reconstructed64(:)))/ ...
    (max(reconstructed64(:))-min(reconstructed64(:))+eps);
reconstructed64Display = imadjust(reconstructed64);
O_Image_FFT_shift = fftshift(fft2(reconstructed64));

%% 5. Signals, encoding spectrum, reconstructed image and image spectrum
resultFigure = figure('Name','Single-pixel experiment','NumberTitle','off', ...
    'Color','w','Position',[50,50,1000,700], ...
    'DefaultAxesFontName',fontName,'DefaultAxesFontSize',fontSize, ...
    'DefaultTextFontName',fontName,'DefaultTextFontSize',fontSize);
resultLayout = tiledlayout(resultFigure,2,2,'TileSpacing','compact', ...
    'Padding','compact');

signalAxes = nexttile(resultLayout);
plot(signalAxes,I1,'LineWidth',1);
hold(signalAxes,'on');
plot(signalAxes,I2,'LineWidth',1);
plot(signalAxes,ratioForDisplay,'LineWidth',1);
xlim(signalAxes,[1,numSamples]);
grid(signalAxes,'on');
xlabel(signalAxes,'Sample');
ylabel(signalAxes,'Normalized intensity');
legend(signalAxes,{'I_1','I_2','I_1 / I_2'},'Location','best', ...
    'FontName',fontName,'FontSize',fontSize);

encodingAxes = nexttile(resultLayout);
plot(encodingAxes,frequencyAxis(1:N^2+1),power2(1:N^2+1),'LineWidth',1);
xlim(encodingAxes,[0,N^2]);
grid(encodingAxes,'on');
xlabel(encodingAxes,'Encoding frequency (Hz)');
ylabel(encodingAxes,'Amplitude');

imageAxes = nexttile(resultLayout);
imshow(reconstructed64Display,[],'Parent',imageAxes);
title(imageAxes,'Reconstruction','FontWeight','normal');

spectrumAxes = nexttile(resultLayout);
imshow(log1p(abs(O_Image_FFT_shift)),[],'Parent',spectrumAxes);
title(spectrumAxes,'Spectrum','FontWeight','normal');