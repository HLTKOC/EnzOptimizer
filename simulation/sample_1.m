% Known ENZ coefficients
close all;

%% Arguments setting
snr = 30;

isGt = true;                            % whether input beta or not

num_enz = 100;                          % number of enz coefficients
state = 0;                              % 0: coefficents is randon
                                        % 1: coefficents is descent


%% Intensity
% set enz coefficients
switch state
    case 0
        p    = 0.3;
        beta = (p*rand( 1, num_enz ) - p/2) + 1i*(p*rand( 1, num_enz ) - p/2);
        beta(1) = 1;
    case 1
        p = 0.5;
        beta = zeros( 1, num_enz );
        beta(2:end) = linspace( p, 0, num_enz-1 );
        beta = beta + 1i*beta;
        beta(1) = 1;
end
Beta = zern.coefTransform( beta );

% Pupil
P   = zern.polynomail( beta, 'quasi' );

mask = real( P );
mask(~isnan( mask )) = 1;
Pha  = angle( P ).*mask;
Amp  = abs( P ).*mask;

% set Intensity
I_gt = enz.getIntensity( beta, 'rect' );

% add noise
I_nos = myAwgn( I_gt, snr );

% select
I_meas = {I_gt, I_nos};

%% show intensity
flag = 1;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag == 1
    figure( 1 )
    colormap( 'jet' )
    for k = 1 : len
        subplot( 2, len, k )
        imagesc( I_gt(:, :, k) ); axis off; axis image; colorbar;
        if k == 1
            title( 'ground truth' );
        end
        
        subplot( 2, len, len + k )
        imagesc( I_nos(:, :, k) ); axis off; axis image; colorbar;
        if k == 1
            title( 'Input' );
        end
    end
end

