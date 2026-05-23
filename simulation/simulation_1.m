%% 1) Declaration object
clc
isDone = 1;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if isDone == 1
    clear, close all;
    scriptDir = fileparts(mfilename('fullpath'));
    addpath(genpath(fullfile(scriptDir, '..', 'lib')));

    % ---------------------------------------------------------------------
    n = 20;
%     z = [-1, 0, -1]; 
    z = [-5, 0, 5];      % micron
    lambda = 0.532;
    na = 0.5;
    pixScale = 4.4/60;
    

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    len  = length( z );
    enz  = ExtendZernike( z, 'n', n, 'pixSize', 100, 'pixScale', pixScale, 'lambda', lambda, 'na', na );
    zern = ZernikePolynomial( 512, 'n', n );
    enz_gspr = ENZ_GSPR( enz );
end

% Generate Intensity
idx = 1;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
switch idx
    case 1
        eval sample_1
    case 2
        eval sample_2
end

%% add noise
snr = 25;

% isNos = 0 时，用的是 I_meas{1} = I_gt，即无噪声数据
% isNos = 1 时，用的是 sample_1.m 里那份 I_nos，即 snr=30 的噪声数据
I_nos = zeros( size( I_gt ) );
for k = 1 : len
    I_nos(:, :, k) = myAwgn( I_gt(:, :, k), snr );
end

% Reconstruction
arity = 100;
iters = 800;
isNos = 0;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
enz_gspr.setInten( I_meas{isNos+1} );
% enz_gspr.setInten( I_nos );
enz_gspr.setArity( arity );
enz_gspr.setTol_val( 1e-7 );
enz_gspr.setTol_grad( 1e-6 );
if isGt
    enz_gspr.setGt( beta );struct
end
% 
enz_gspr.setIterations( iters );
X = enz_gspr.Run( true );
if isGt
    X = X/X(1)*beta(1);
end
x = enz.coefTransform( X, 'isMtrx', true );

% Erro = real( Beta - X ) + 1i*imag( Beta - X );

%%%%%%%%%%%%%%%%%% 
% Comparison
clc
% Imaging space
enz_gspr.plotPSF( 'figure', 2 )
enz_gspr.plotBar( 'figure', 3, 'isPlotGt', isGt )

% pupil plane
P_ct   = zern.polynomail( x/x(1)*beta(1), 'quasi' );
amp_ct = abs( P_ct );
pha_ct = angle( P_ct );

amp_erro = abs( Amp - amp_ct ).*mask;
pha_erro = abs( Pha - pha_ct ).*mask;

Pupil = { Amp, Pha/(2*pi);...
          amp_ct,   pha_ct/(2*pi);...
          amp_erro, pha_erro/(2*pi);...
         };

Amp(isnan( Amp )) = 0;
Pha(isnan( Pha )) = 0;
amp_ct(isnan( amp_ct )) = 0;
pha_ct(isnan( pha_ct )) = 0;
amp_erro(isnan( amp_erro )) = 0;
pha_erro(isnan( pha_erro )) = 0;

amp_rmse = compute_rmse( Amp, amp_ct );
pha_rmse = compute_rmse( Pha - mean( Pha(:) ), pha_ct - mean( pha_ct(:) ) );
% pha_erro( isnan( pha_erro ) ) = 0;
% pha_rmse = sqrt( sum(  (pha_erro - mean( pha_erro(:) )).^2/nnz( pha_erro ), 'all' ) );

Amp = Amp.*mask;
Pha = Pha.*mask;

text  = { 'amp-gt', 'pha-gt';...
          'amp-ct', 'pha-ct';...
          ['RMSE:', num2str( amp_rmse ), '; Mean: ', num2str( sum( amp_erro(:) )/nnz( amp_erro(:)))], ...
          ['RMSE:', num2str( pha_rmse ), '; Mean: ', num2str( sum( pha_erro(:) )/nnz( pha_erro(:))), '; Max: ', num2str( max(pha_erro(:)))], ...
         };

figure( 5 )
colormap( 'jet' )
k = 1;
for p = 1 : 3
    for q = 1 : 2
        subplot( 3, 2, k )
        imagesc( Pupil{p, q} ); axis off; axis image; h = colorbar;
%         title( text{p, q} )
        k = k + 1;
        
        if p == 2 && q == 2
            caxis( [min( Pha(:) ), max( Pha(:))]/(2*pi) );
        end
        if q == 2
            set(get(h,'Title'),'string','𝝀');
        end
    end
end
% caxis( [-sum( pha_erro(:) )/nnz( pha_erro(:)), sum( pha_erro(:) )/nnz( pha_erro(:))]*2 );
subplot( 3, 2, 5 )
caxis( [-0.1, 0.1] )
subplot( 3, 2, 6 )
% caxis( [-0.04, 0.04] )
caxis( [-0.01, 0.01] );

disp( ['Amp: ', text{3, 1}] )
disp( ['Pha: ', text{3, 2}] )

%%
% y1 = [0.01039, 0.01442, 0.017534, 0.021808, 0.030659, 0.045633];
% y2 =[ 0.019193, 0.027254, 0.028114, 0.031805, 0.045766, 0.065888];
% 
% figure( 2023 )
% p1= plot( y1, 'o', 'MarkerSize',5, 'LineWidth',3, 'LineStyle', '-');
% hold on
% p2 = plot( y2, 's', 'MarkerSize',5, 'LineWidth',3, 'LineStyle', '--' );
% hold off
% 
% xlabel( 'SNR (dB)' );
% ylabel( 'RMSE' );
% set(gca,'xminortick','on',...
%         'fontsize', 12, 'FontName','Times New Roman', 'fontweight','bold');
% set(gca,'XTick',1:6, 'YTick', 0:0.005:0.07)
% set(gca,'XTickLabel',{'40','35','30', '25', '20', '15'})
% legendText = legend([p1,p2],'Amplitude','Phase','FontSize', 16,'FontName','Times New Roman','location','northwest');  % 设置图例
% set(legendText,'Orientation','horizon');  % 默认垂直排列  改为水平排列