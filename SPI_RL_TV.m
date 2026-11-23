function estimate = SPI_RL_TV(image,psf,iterations,lambdaTV)
%SPI_RL_TV Accelerated Richardson-Lucy reconstruction with TV regularization.
%   Uses 2-D double images and circular convolution, without damping or weights.

%% Initialize the convolution operator and iteration history
transferFunction = psf2otf(psf,size(image));
adjointTransfer = conj(transferFunction);
normalization = real(ifftn(adjointTransfer.*fftn(ones(size(image))))) + sqrt(eps);
observedImage = max(image,0);
estimate = image;
previousEstimate = zeros(size(image));
residualHistory = zeros(numel(image),2);
acceleration = 0;

%% Apply accelerated RL updates and the signed TV gradient
for iteration = 1:iterations
    if iteration > 2
        acceleration = (residualHistory(:,1).'*residualHistory(:,2))/ ...
            (residualHistory(:,2).'*residualHistory(:,2)+eps);
        acceleration = min(max(acceleration,0),1);
    end
    prediction = max(estimate+acceleration*(estimate-previousEstimate),0);
    blurredPrediction = real(ifftn(transferFunction.*fftn(prediction)));
    blurredPrediction(blurredPrediction == 0) = eps;
    ratio = observedImage./blurredPrediction + eps;
    rlCorrection = real(ifftn(adjointTransfer.*fftn(ratio)))./normalization;

    [gradientX,gradientY] = gradient(prediction);
    gradientNorm = sqrt(gradientX.^2+gradientY.^2+eps);
    tvGradient = -divergence(gradientX./gradientNorm,gradientY./gradientNorm);
    previousEstimate = estimate;
    estimate = max(prediction.*(rlCorrection-lambdaTV.*tvGradient),0);
    residualHistory = [estimate(:)-prediction(:),residualHistory(:,1)];
end
end
