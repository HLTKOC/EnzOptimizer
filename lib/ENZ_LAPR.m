classdef ENZ_LAPR < handle
    %
    % Description
    % -----------
    % 
    % -----------
    %
    properties (SetAccess = private, Hidden = true)
        enzObj          % extend-Nijboer class: ExtendZernike
        
        I_meas          % input intensity set being measured
        isI_xy          % record the state of I_meas
        I_pol           % polar form of I_meas, if I_meas is polar form, it will not exit
                        
        m_pos           % m_pos       positive part of m.array 
        j_pos           % j_pos       according positive part of m.array

        Rho             % Rho               polar coordinate, direct create
        Theta           % Theta             polar coordinate, direct create
        
        psi             % psi               vnm_z_r_j*conj( vnm_z_r_j(:, :, 1) )
        
        retriv_set      % retriv_set.j:     maximum number of transition matrix, m=0,1,2,..m_max
                        % retriv_set.matrx: transition matrix using in old enz phase retrieval algorithm
                        % (len_m, len_m, 4, retriv_se.j), 1: Re_cos; 2: Im_cos; 3: Re_sin; 4: Im_sin
                        %
                        % retriv_set.m_array: m array, only positive part, using in retrieval algorithm
 
        arity           % arity of beta
        gt_len          % length of beta_gt                
                        
        beta            % retrieval result
        beta_gt         % ground true, if no input, it will be setted to 0.
        
        max_iter        % maximum iterations

        f_history       % record the mse of intensity at each iterations
        xmse_history    % record the mse of beta at each iterations
        
        verbose         % whether show the procedure of debug
        save_iter       % whether save results at each iteration
        
        tol             % tolerance of intensiy between I_meas and construction
        tol_beta        % tolerance of beta between beta_gt and retrieval beta
    end
    
    methods( Access = private, Hidden = true )
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        function res = innerProduct( self, gamma, psi)
            % perform inner product operation
            %
            mid = gamma.*conj(psi).*self.Rho;
            res = sum(mid(:));
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function updateParam( self, j )
            % the change of retriv_set in the situation of outputing different beta
            % compute retriv_set.j, retriv_set.m_array, length of beta
            %
            if j >= self.enzObj.j.max
                if j ~= self.enzObj.j.max
                    fprintf( 2, 'warning: ');
                    fprintf( 'Arity out of range, trancate to maximum, %d.\n', self.enzObj.j.max );
                end 
                self.arity              = self.enzObj.j.max;
                self.retriv_set.j       = 1 + self.enzObj.m.max;
                % remove negetive part of self.m.array, just positive part
                self.retriv_set.m_array = self.enzObj.m.array(find( self.enzObj.m.array >= 0 )); 
                self.beta               = zeros( 1, self.enzObj.j.max );
            else
                n     = self.enzObj.j2nm( j );
                self.arity = self.enzObj.nm2j( n, n );
                if j ~= self.arity
                    fprintf( 'Arity is amended to %d!\n', self.arity );
                end
                % remove negetive part of self.m.array, jus tpositive part
                m_array                 = self.enzObj.m.array(1 : self.arity);
                self.retriv_set.m_array = m_array(find( m_array >= 0 )); 
                self.retriv_set.j       = n + 1;
                self.beta               = zeros( 1, self.arity );
            end
            self.retriv_set.matrx = [];
            if self.gt_len < self.arity
                self.beta_gt(self.arity) = 0;
                self.gt_len               = self.arity;
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        function gamma = getGramma_m( self, I_meas )
            % get gramma_m, using for enz retrieval algorithm
            %
            % gramma: (z, r, retriv_set.j)
            %
            mid_cos = zeros( self.retriv_set.j, self.enzObj.pix.size, self.enzObj.z_len );
            mid_sin = zeros( size( mid_cos ) );
            for k = 0 : (self.retriv_set.j - 1)
                mid_cos(k+1, :, :)...
                    = 1/(pi)*sum( I_meas.*cos(k*self.Theta)*(2*pi/self.enzObj.pix.size), 1 );
                mid_sin(k+1, :, :)...
                    = 1/(pi)*sum( I_meas.*sin(k*self.Theta)*(2*pi/self.enzObj.pix.size), 1 );
            end
            gamma.cos = permute( mid_cos, [3 2 1] );
            gamma.sin = permute( mid_sin, [3 2 1] );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function computeRetrivSet( self )
            % compute retrieval set for the procedure of old enz phase
            % retrieval algorithm
            %
            self.retriv_set.matrx = ones( ceil( (self.enzObj.m.max+1)/2 ),...
                         ceil( (self.enzObj.m.max+1)/2 ), 4, (self.enzObj.m.max+1) )*nan;
            for k = 0 : self.enzObj.m.max
                idx_m = find( self.m_pos == k );
                len_m = length( idx_m );
                for idx_n1 = 1 : len_m
                    for idx_n = 1 : len_m
                        self.retriv_set.matrx(idx_n1, idx_n, 1, (k+1))...
                                = self.innerProduct(real( self.psi(:, :, idx_m(idx_n)) ),...
                                real( self.psi(:, :, idx_m(idx_n1))) );
                        self.retriv_set.matrx(idx_n1, idx_n, 2, (k+1))...
                                = self.innerProduct(-1*imag( self.psi(:, :, idx_m(idx_n)) ),...
                                -1*imag( self.psi(:, :, idx_m(idx_n1))) );
                        if k ~= 0
                                self.retriv_set.matrx(idx_n1, idx_n, 3, (k+1))...
                                        = self.innerProduct(-1*imag( self.psi(:, :, idx_m(idx_n)) ),...
                                        -1*imag( self.psi(:, :, idx_m(idx_n1))) );
                                self.retriv_set.matrx(idx_n1, idx_n, 4, (k+1))...
                                        = self.innerProduct(-1*real( self.psi(:, :, idx_m(idx_n)) ),...
                                        -1*real( self.psi(:, :, idx_m(idx_n1))) );
                        end
                    end
                end 
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function solve( self, I_meas )
            % compute coeffcients of beta_m
            %
            % psi: (1i).^m*vnm.*conj(v00)
            % gamma: including gamma.cos and gamma.sin
            % m_array: represent remove negetive part of self.m.array, just
            %          positive part
            % m: represent the value, m, selected by user
            %
            gamma = self.getGramma_m( I_meas );
            if isempty( self.retriv_set.matrx )
                self.computeRetrivSet( );
            end
            m_array   = self.enzObj.m.array( 1:self.arity );
            self.beta = zeros( 1, self.arity );
            for k = 0 : (self.retriv_set.j - 1)
                idx_m = find( self.retriv_set.m_array == k );
                len_m = length( idx_m );
                ReMtrx_n1_1_m_cos = zeros(len_m, 1);     ReMtrx_n1_1_m_sin = zeros(len_m, 1);
                ImMtrx_n1_1_m_cos = zeros(len_m, 1);     ImMtrx_n1_1_m_sin = zeros(len_m, 1);
                for idx_n1 = 1 : len_m
                    ReMtrx_n1_1_m_cos(idx_n1, 1) = self.innerProduct( ...
                            gamma.cos(:, :, k+1), real( self.psi(:, :, idx_m(idx_n1 )) ) );
                    ImMtrx_n1_1_m_cos(idx_n1, 1) = self.innerProduct( ...
                            gamma.cos(:, :, k+1), -1*imag( self.psi(:, :, idx_m(idx_n1)) ) );
                    if k ~= 0
                        ReMtrx_n1_1_m_sin(idx_n1, 1) = self.innerProduct( ...
                                gamma.sin(:, :, k+1), -1*imag( self.psi(:, :, idx_m(idx_n1 )) ) );
                        ImMtrx_n1_1_m_sin(idx_n1, 1) = self.innerProduct( ...
                                gamma.sin(:, :, k+1), -1*real( self.psi(:, :, idx_m(idx_n1)) ) );
                    end
                end
                Mtrx_n1_n_m = self.retriv_set.matrx(1:len_m, 1:len_m, :, (k+1) );
                if k == 0
                    Re_beta_0    = pinv(Mtrx_n1_n_m(:, :, 1))*ReMtrx_n1_1_m_cos;
                    Im_beta_0    = pinv(Mtrx_n1_n_m(:, :, 2))*ImMtrx_n1_1_m_cos;
                    beta_00      = sqrt( Re_beta_0(1)/8);
                    Re_beta_0(1) = beta_00^2*16;
                    Re_beta_0    = Re_beta_0./beta_00/16;
                    %
                    Im_beta_0(1) = 0;
                    Im_beta_0    = Im_beta_0./beta_00/16;
                    %
                    beta_0       = (Re_beta_0 + 1i*Im_beta_0).';
                    %
                    self.beta(find( m_array == 0 )) = beta_0; %#ok<*FNDSB>
                else
                    beta_00        = self.beta(1);
                    Re_beta_m_cos  = pinv(Mtrx_n1_n_m(:, :, 1))*ReMtrx_n1_1_m_cos;
                    Im_beta_m_cos  = pinv(Mtrx_n1_n_m(:, :, 2))*ImMtrx_n1_1_m_cos;
                    Re_beta_m_sin  = pinv(Mtrx_n1_n_m(:, :, 3))*ReMtrx_n1_1_m_sin;
                    Im_beta_m_sin  = pinv(Mtrx_n1_n_m(:, :, 4))*ImMtrx_n1_1_m_sin;
                    %
                    Re_beta_m_pos  = (Re_beta_m_cos + Re_beta_m_sin)/2/(8*beta_00);
                    Im_beta_m_pos  = (Im_beta_m_cos + Im_beta_m_sin)/2/(8*beta_00);
                    Re_beta_m_nega = (Re_beta_m_cos - Re_beta_m_sin)/2/(8*beta_00);
                    Im_beta_m_nega = (Im_beta_m_cos - Im_beta_m_sin)/2/(8*beta_00);
                    %
                    beta_m_pos     = (Re_beta_m_pos + 1i*Im_beta_m_pos).';
                    beta_m_nega    = (Re_beta_m_nega + 1i*Im_beta_m_nega).';
                    %
                    self.beta(find( m_array == k ))  = beta_m_pos; 
                    self.beta(find( m_array == -k )) = beta_m_nega; 
                end
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function L = intenMse( self, I )
            % MSE of Intensity
            % 
            if self.isI_xy
                I_ct = self.enzObj.getIntensity( self.beta, 'rect' );
                erro = abs( I_ct - self.I_meas ).^2;
            else
                erro = abs( I - self.I_pol ).^2;
            end
            L = 1/2*sum( erro(:) );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function mse = betaMse( self, x )
            % MSE of coefficients
            % 
            if self.arity < self.gt_len
                x(self.gt_len) = 0;
                N              = self.gt_len;
            else
                N              = self.arity;
            end
            erro = abs( real( x ) - real( self.beta_gt ) ) + abs( imag( x ) - imag( self.beta_gt ) );
            mse = 1/(2*N)*sum( erro(:) );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function prompt( self )
            % prompt default setting
            % 
            fprintf( 'Basic setting of ENZ_LAPR:\n' );
            fprintf( '\t\tArity:           %d\n', self.arity );
            fprintf( '\t\tIterations:      %d\n', self.max_iter );
            fprintf( '\t\tTol_val:         %.1e\n', self.tol );
            fprintf( '\t\tTol_beta:        %.1e\n', self.tol_beta );
            fprintf( '\t\tSave state:      %d\n', self.save_iter );
            fprintf( '\t\tVerbose:         %d\n', self.verbose);
        end
    end
    
    methods
        function self = ENZ_LAPR( enzObj )
            % constructor
            % 
            self.enzObj    = enzObj;
            self.m_pos     = enzObj.m.array(find( enzObj.m.array >= 0 ));
            self.j_pos     = self.enzObj.j.array(find( enzObj.m.array >= 0 ));
            % 
            self.Theta     = enzObj.crdnt_enz.theta.matx;
            self.Rho       = enzObj.crdnt_enz.r.matx(1:enzObj.z_len, :);
            % 
            enzObj.startExtendZernike( 'vnm_z_r_j' );
            self.psi       = enzObj.vnm.z_r_j.*conj( enzObj.vnm.z_r_j(:, :, 1) );
            % 
            self.gt_len    = enzObj.j.max;
            self.beta_gt   = zeros( 1, enzObj.j.max );
            updateParam( self, enzObj.j.max );
            % 
            self.max_iter     = 100;
            self.f_history    = ones( 1, self.max_iter )*nan;
            self.xmse_history = ones( 1, self.max_iter )*nan;
            % 
            self.verbose   = true;
            self.save_iter = true;
            % 
            self.tol       = 1e-5;
            self.tol_beta  = 1e-5;
            % 
            prompt( self );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setInten( self, I_meas, isIxy )
            % set the object intensity used to approximate
            % 
            self.isI_xy = isIxy;
            if isIxy
                self.I_meas = I_meas;
                self.I_pol  = self.enzObj.rect2polar( I_meas );
            else
                self.I_meas = I_meas;
                self.I_pol   = [];
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setGt( self, x )
            % set ground ture of beta
            % 
            x = x(:);
            x_len = length( x );
            if x_len > self.enzObj.j.max
                printf( 'ENZ_LAPR::setGt, length of input is longer than maxlength %d\n', self.enzObj.j.max );
                printf( '                 trancate it to maxlength.\n' );
                self.beta_gt  = x(1:self.enzObj.j.max).';
                self.gt_len   = self.enzObj.j.max;
            else
                self.beta_gt  = x.';
                self.gt_len = x_len;
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setArity( self, arity )
            % set size of beta
            % 
            self.updateParam( arity );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setIterations( self, iter )
            % set maximum iterations
            % 
            self.max_iter     = iter;
            self.f_history    = ones( 1, self.max_iter )*nan;
            self.xmse_history = ones( 1, self.max_iter )*nan;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setVerbose( self, state )
            % set state of verbose, state is bool
            % 
            self.verbose = state;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setSaveSetting( self, state )
            % set the state of saving, state is bool
            % 
            self.save_iter = state;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setTolerance( self, tol )
            % set tolerance, intensity
            % 
            if tol <= 0
                error( '%ENZ_LAPR::setTolerance, bad tolerance to f, %g!\n', tol );
            end
            self.tol = tol;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setTol_betaMse( self, tol )
            % set tolerance beta mse
            % 
            if tol <= 0
                error( '%ENZ_LAPR::setTol_betaMse, bad tolerance, %g!\n', tol );
            end
            self.tol_beta = tol;
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function I = getLinearIntensity( self, x )
            % get the linear appriximation of intensity 
            % I: (theta, r, z)
            %
            % Translate matrix to array
            x_siz = size( x );
            if ( x_siz(1) == 1 ) || ( x_siz(2) == 1 )
                x_len = max( x_siz );
            else
                x = self.enzObj.coefTransform( x, 'isMtrx', true );
                x_len = length( x );
            end
            % 
            % Trancation x 
            if x_len > self.enzObj.j.max
                fprintf( 2, 'warning: \n');
                fprintf( 'Length of x is larger than longest length.\n' );
                fprintf( 'Trancate it to the longest length, %d\n', self.enzObj.j.max );
                x     = x(1 : self.enzObj.j.max);
                x_len = self.enzObj.j.max;
            end
            psi_j  = @(x) repmat( permute( self.psi(:, :, x), [3, 2, 1] ), [self.enzObj.pix.size, 1, 1] );
            m_abs  = abs( self.enzObj.m.array );
            I      = 0;
            for k = 1 : x_len
                if x(k) ~= 0
                    look_up = self.enzObj.nm2j( self.enzObj.n.array(k), abs( m_abs(k) ) );
                    idx_j = find( self.j_pos == look_up );
                    if k == 1
                        I = I + 4*x(1)*conj( x(1) )*psi_j(idx_j);
                    else
                        I = I + 8*x(1)*(...
                              real( x(k) )*real( psi_j(idx_j) ).*cos( self.enzObj.m.array(k)*self.Theta )...
                            - real( x(k) )*imag( psi_j(idx_j) ).*sin( self.enzObj.m.array(k)*self.Theta )...
                            - imag( x(k) )*real( psi_j(idx_j) ).*sin( self.enzObj.m.array(k)*self.Theta )... 
                            - imag( x(k) )*imag( psi_j(idx_j) ).*cos( self.enzObj.m.array(k)*self.Theta ) );
                    end
                end
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function beta = Run( self, isOutMtrx )
            % run retrieval algorithm
            % 
            if self.isI_xy
                I     = self.I_pol;
                I_upd = self.I_pol;
            else
                I     = self.I_meas;
                I_upd = self.I_meas;
            end
            % 
            if self.verbose
                fprintf( 2, '\nENZ_LAPR running:\n' );
            end
            tic
            for k = 1 : self.max_iter
                self.solve( I_upd );
                I_cst = self.enzObj.getIntensity( self.beta, 'pol' );
                I_upd = I - ( I_cst - self.getLinearIntensity( self.beta ) );
                %
                f_erro = self.intenMse( I_cst );
                x_erro = self.betaMse( self.beta );
                if self.verbose
                    fprintf( '%3d-> Residual-y = %8.4g, Residual-x = %8.4g\n', ...
                        k, f_erro, x_erro );
                end
                %
                if self.save_iter
                    self.f_history(k)    = f_erro;
                    self.xmse_history(k) = x_erro;
                end
                %
                if (f_erro < self.tol) || (x_erro < self.tol_beta)
                    fprintf( 2, '\nSuccess!\n' );
                    break;
                else
                    if k == self.max_iter
                        fprintf( 2, '\nCome to max iteration number, fail!\n' );
                        break;
                    end
                end
            end
            toc
            %
            if isOutMtrx
                beta = self.enzObj.coefTransform( self.beta );
            else
                beta = self.beta;
            end
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function plotBar( self, varargin )
            % plot bata bar
            % 
            p = inputParser;
            p.addOptional( 'figure',   0,     @isnumeric );
            p.addOptional( 'isPlotGt', false, @islogical );
            p.parse( varargin{:} );
            if p.Results.figure
                figure( p.Results.figure )
            else
                figure
            end
            %
            if p.Results.isPlotGt
                if self.arity < self.gt_len
                    N = self.gt_len;
                else
                    N = self.arity;
                end
                y = zeros( N, 2 );
                y(1:self.arity, 1) = self.beta(:);
                y(1:self.gt_len, 2) = self.beta_gt(:);
            else
                y = self.beta(:);
            end
            %
            subplot( 2, 1, 1 )
            bar( real( y ), 0.6  );
            xlabel( 'Sequence of coefficients ');
            ylabel( 'Real parts of coefficients');
            subplot( 2, 1, 2 )
            bar( imag( y ), 0.6  );
            xlabel( 'Sequence of coefficients ');
            ylabel( 'Imaginary parts of coefficients');
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function plotLine( self, varargin )
            % plot line chart of beta error, err = beta - beta_gt
            % 
             p = inputParser;
            p.addOptional( 'figure',   0,     @isnumeric );
            p.parse( varargin{:} );
            if p.Results.figure
                figure( p.Results.figure )
            else
                figure
            end
            %
            if self.arity < self.gt_len
                N = self.gt_len;
            else
                N = self.arity;
            end
            y                     = zeros( 2, N );
            y(1, 1 : self.gt_len) = self.beta_gt(:).';
            y(2, 1 : self.arity)  = self.beta(:).';
            erro = y(1, :) - y(2, :);
            % 
            subplot( 2, 1, 1 )
            hold on
            plot( real( erro ) );
            xlabel( 'Coefficients');
            ylabel( 'Error of real coefficients');
            hold off
            %
            subplot( 2, 1, 2 )
            hold on
            plot( imag( erro ) );
            xlabel( 'Coefficients');
            ylabel( 'Error of imaginary coefficients');
            hold off
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            beta_erro = abs( sum( erro(:) ) )/N
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function plotXmse( self, varargin )
            % plot mse of x for x_gt in each iteration
            % 
            p = inputParser;
            p.addOptional( 'figure', 0, @isnumeric );
            p.parse( varargin{:} );
            if p.Results.figure
                figure( p.Results.figure )
            else
                figure
            end
            % Delete nan data
            x_vector = self.xmse_history;
            x_vector( isnan( x_vector ) ) = [];
            % 
            hold on
            plot( x_vector );
            xlabel( 'iterations')
            ylabel( 'mse of coefficients');
            hold off
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function plotObjFuncErr( self, varargin )
            p = inputParser;
            p.addOptional( 'figure', 0, @isnumeric );
            p.parse( varargin{:} );
            % 
            if p.Results.figure
                figure( p.Results.figure )
            else
                figure
            end
            % Detete nan data
            f_vector = self.f_history;
            f_vector( isnan( f_vector ) ) = [];
            plot( f_vector );
            xlabel( 'iterations')
            ylabel( 'mse of intensity');
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function plotPSF( self, varargin )
            % plot psf image including raw, construction and error
            % 
            p = inputParser;
            p.addOptional( 'figure', 0, @isnumeric );
            p.parse( varargin{:} );
            if p.Results.figure
                close( figure( p.Results.figure ) );
                figure( p.Results.figure )
            else
                figure
            end
            colormap( 'jet' )
            num = self.enzObj.z_len;
            if self.isI_xy
                I_cst = self.enzObj.getIntensity( self.beta, 'rect');
                I     = self.I_meas;
            else
                I_cst = self.enzObj.getIntensity( self.beta, 'pol');
                I     = self.I_pol;
            end
            I_erro = abs( I - I_cst );
            v_max  = max( [max( self.I_meas(:) ), max( I_cst(:) )] );
            %
            for k = 1 : num
                mySubplot( 3, num, k );
                imagesc( I(:, :, k) );
                caxis( [0, v_max] )
                axis square; axis off;
                %
                mySubplot( 3, num, num + k );
                imagesc( I_cst(:, :, k) );
                caxis( [0, v_max] )
                axis square; axis off;
                %
                mySubplot( 3, num, 2*num + k );
                imagesc( I_erro(:, :, k) );
                axis square; axis off;
            end
            mySubplot( [0, 2], 3)
            caxis( [0, v_max] )
            mySubplot( [2, 3], 3)
            caxis( [0, max( I_erro(:) )] )
            hold off;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function pupl = plotPupil( self, zernObj, varargin )
            % plot amplitude and phase of pupil function
            % zernObj is the object of zernike polynomial
            % 
            p = inputParser;
            p.addOptional( 'figure', 0, @isnumeric );
            p.parse( varargin{:} );
            if p.Results.figure
                close( figure( p.Results.figure ) );
                figure( p.Results.figure )
            else
                figure
            end
            colormap( 'jet' )
            pupl      = zernObj.polynomail( self.beta, 'quasi' );
            Amp       = abs( pupl );
            phase     = angle( pupl );
            mt        = zernObj.getMomentSet( phase, 'normal', 'number', 3);
            phase_0 = phase - zernObj.polynomail( mt, 'normal' );
            phase_crt = ( phase_0 - 2*pi ).*( phase_0 > pi )...
                    + phase_0.*( (phase_0 <= pi)&(phase_0 >= -pi) )...
                    + ( phase_0 + 2*pi ).*( phase_0 < -pi );
            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            pupl_gt  = zernObj.polynomail( self.beta_gt, 'quasi' );
            phase_gt = angle( pupl_gt );
            erro = abs( phase - phase_gt );
            erro(isnan( erro )) = 0;
            [rows, cols] = size( erro );
            phase_erro = sum( erro(:) )/(rows*cols)
            % 
            Amp_gt = abs( pupl_gt );
            erro = abs( Amp - Amp_gt );
            erro(isnan( erro )) = 0;
            Amp_erro = sum( erro(:) )/(rows*cols)
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            
            %
            % plot image
            subplot( 2, 2, 1 )
            h = imagesc( Amp ); 
            axis square; axis off;
            colorbar;
            set( h, 'alphadata',~isnan( Amp ) );
            caxis( [min( Amp_gt(:) ), max( Amp_gt(:) )] );
            %
            subplot( 2, 2, 2 )
            h = imagesc( phase ); 
            axis square; axis off;
            colorbar;
            set( h, 'alphadata',~isnan( phase ) );
            caxis( [-pi, pi] );
            % 
            subplot( 2, 2, 4 )
            h = imagesc( phase_crt ); 
            axis square; axis off;
            colorbar;
            set( h, 'alphadata',~isnan( phase_crt ) );
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            caxis( [-1.5, 1.5] );
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        end
    end
    
end