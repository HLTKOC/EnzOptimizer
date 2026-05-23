classdef ZernikePolynomial < ZernikeSetting
    %
    % Description
    % -----------
    % 
    % -----------
    %
    properties ( Access = private, Hidden = true )
        crdnt           % crdnt.size:            the number of pixels in raw
                        % crdnt.scale:           the sacle of picture
                        % which display the largest length of side of input object
                        % becasue we want to create a circle needing a square
                        % and we choose the largest length of object to be
                        % the length of our circle
                        %
                        % crdnt.theta:           coordinate, theta
                        % crdnt.rho:             coordinate, rho
                        % crdnt.object_mask:     objection mask
                        % for example: picture.*picture_mask
                        
        dim             % the dimeter of circle
                        
        method          % selected method for computing Rnm and Znm
        
        zernSet         % zernSet.norm:     the normal zernike set whose angle factor is
                        %              sin or cos.
                        % zernSet.quasi:    quasi-zernike set whose angle
                        %              factor is exponent
                        % if it does not invoke self.computeZernikeSet( ),
                        % zernikeSet = []; if it does, it will be 3
                        % dimension tensor whose third componment can be
                        % depicted according to array, n and m.
    end
     
    %                     _          _   _
    %   __ _ _  _ __ _ __| |_ _ __ _| |_(_)__
    %  / _` | || / _` / _` | '_/ _` |  _| / _|
    %  \__, |\_,_\__,_\__,_|_| \__,_|\__|_\__|
    %     |_|
    %
    methods(Access = private, Hidden = true)
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        % 直接计算径向多项式
        function rnm = Direct( self, n, m )
            % using factorial function to create rnm
            %
            rnm     = zeros(self.crdnt.size);
            m       = abs(m);                         % absolute value of m
            for s = 0 : (n - m)/2
                c   = (-1)^s*factorial(n - s)/factorial(s)/...
                           factorial((n + m)/2-s)/factorial((n - m)/2 - s);
                rnm = rnm + c*self.crdnt.rho.^(n - 2*s);
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        % 计算径向多项式用 Belkasim 的递推公式
        function [ rnm, rn ] = Belkasim( self, n, m )
            % using Belkasim's method to create rnm
            %
            % rnm: matrix connected to n, m
            % rn: 3D tensor, third component connected to m, (1, n) -- (nm, n1)
            %
            rn      = zeros( self.crdnt.size, self.crdnt.size, (n+mod( n,2 ))/2 + mod( n+1,2 ) );
            m       = abs(m);                         % absolute value of m
            delta   = n - m;
            switch delta
                case 0
                    rnm         = self.crdnt.rho.^n;
                    rn          = rnm;
                case 2
                    rnm         = n*self.crdnt.rho.^n...
                                    - (n - 1)*self.crdnt.rho.^(n - 2);
                    rn(:, :, 1) = self.crdnt.rho.^n;
                    rn(:, :, 2) = rnm;
                otherwise
                    recurNum = delta/2 - 1;
                    for ii = 1 : recurNum
                        if ii == 1
                            R1               = self.crdnt.rho.^n;
                            R2               = n*self.crdnt.rho.^n - ...
                                                (n - 1)*self.crdnt.rho.^(n - 2);
                            m_update         = n - 4;
                            rn(:, :, ii)     = R1;
                            rn(:, :, ii + 1) = R2;
                        else
                            R1               = R2;
                            R2               = R3;
                            m_update         = m_update - 2;
                        end
                        H3 = -4*(m_update + 2)*(m_update + 1)/(n + m_update + 2)/(n - m_update);
                        H2 = H3*(n + m_update + 4)*(n - m_update - 2)/4/(m_update + 3) + (m_update + 2);
                        H1 = (m_update + 4)*(m_update + 3)/2  - (m_update + 4)*H2 + H3*(n + m_update + 6)*...
                            (n - m_update - 4)/8;
                        R3 = H1*R1 + (H2 + H3*self.crdnt.rho.^(-2)).*R2;
                        rn(:, :, ii + 2) = R3;
                    end
                    rnm = R3;
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        function rnm = Rnm( self, n, m )
            % generate Rnm
            % 
            if mod(n - m, 2) ~= 0 
                error('ZernikePolynomial: n - m must be even!\n' );
            elseif m > n
                error('ZernikePolynomial: m must be smaller than n!\n')
            end
            switch self.method
                case 'Direct'
                    rnm      = self.Direct( n, m );
                case 'Belkasim'
                    [rnm, ~] = self.Belkasim( n, m );
                otherwise
                    error('ZernikePolynomial::Rnm, no this method, %s!\n', self.method );
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function updateCoordinate( self, size, scale, dim )
            % set coordinate
            %
            if size <= 0 || mod( size, 2 )
                error( 'ZernikePolynomial: size must be > 0 and even.\n');
            end
            if dim > scale
                fprintf( 2, 'warning: ' );
                fprintf( 'dimeter selected over the scope of coordinate, cut it to the largest one, %d.\n',...
                    scale );
                dim = scale;
            elseif dim < 0
                error( 'ZernikePolynomial: dimeter must be positive.\n' );
            end
            % coordinate: crdnt.object_mask, crdnt.pol(theta, rho) 
            self.crdnt.size  = size;
            self.crdnt.scale = scale;
            self.dim         = dim;
            x                = linspace( -scale/2, scale/2, size );
            y                = linspace( scale/2, -scale/2, size );
            [xm, ym]         = meshgrid( x, y );
            [theta, rho]     = cart2pol( xm, ym );
            %
            % crdnt.object_mask get
            self.crdnt.object_mask                          = 1*(rho <= dim/2);
            self.crdnt.object_mask(~self.crdnt.object_mask) = nan;
            %
            % crdnt.pol get
            self.crdnt.theta   = theta.*self.crdnt.object_mask;
            self.crdnt.rho     = rho/(dim/2).*self.crdnt.object_mask;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function resetZernSet( self )
            % Retset Zernike set, which make zernike set empty
            % 
            self.zernSet.norm  = [];
            self.zernSet.quasi = [];
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        function computeQuasiZernSet( self )
            self.zernSet.quasi = zeros( self.crdnt.size, self.crdnt.size, self.j.max );
            switch self.method
                case 'Direct' 
                    for ii = 1 : self.j.max
                        rnm  = self.Direct( self.n.array(ii), self.m.array(ii) );    
                        self.zernSet.quasi(:, :, ii)... 
                             = rnm.*exp(1i*self.m.array(ii)*self.crdnt.theta);
                    end
                case 'Belkasim'
                    cnt = 0;
                    for ii = 0 : self.n.max
                        cnt = cnt + ii;          % count cumulative quantity
                        if mod(ii, 2) == 0
                            [~, rn] = self.Belkasim( ii, 0 );
                            for jj = 1 : (ii/2 + 1)           % ii/2 + 1 => even: m, m-2,..., 0
                                self.zernSet.quasi( :, :, (cnt+jj) )...
                                    = rn(:, :, jj).*exp(1i*self.m.array(cnt+jj)*self.crdnt.theta);
                                if jj == (ii/2 + 1)           % m = 0 not compute twice
                                    break;
                                end
                                if (cnt+ii+2-jj) <= (self.j.max+1)
                                    self.zernSet.quasi( :, :, (cnt+ ii+2-jj) )...
                                        = rn(:, :, jj).*exp(1i*self.m.array(cnt+ ii+2-jj)*self.crdnt.theta);
                                end
                            end
                        else
                            [~, rn] = self.Belkasim( ii, 1 );
                            for jj = 1 : (ii+1)/2           % (ii+1)/2 => odd: m, m-2,..., 1
                                self.zernSet.quasi( :, :, (cnt+jj) )...
                                        = rn(:, :, jj).*exp(1i*self.m.array(cnt+jj)*self.crdnt.theta);
                                if (cnt+ii+2-jj) <= (self.j.max+1)
                                    self.zernSet.quasi( :, :, (cnt+ii+2-jj) )...
                                        = rn(:, :, jj).*exp(1i*self.m.array(cnt+ii+2-jj)*self.crdnt.theta);
                                end
                            end
                        end
                    end
                otherwise
                    error('ZernikePolynomial::computeQuasiZernSet, no this method, %s!\n', self.method );
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        function computeZernSet( self )
            self.zernSet.norm = zeros( self.crdnt.size, self.crdnt.size, self.j.max );
            m = abs( self.m.array );
            switch self.method
                case 'Direct' 
                    for ii = 1 : self.j.max
                        rnm  = self.Direct( self.n.array(ii), self.m.array(ii) ); 
                        if self.m.array( ii ) < 0
                            self.zernSet.norm(:, :, ii)... 
                                 = rnm.*sin( m(ii)*self.crdnt.theta );
                        else
                            self.zernSet.norm(:, :, ii)... 
                                 = rnm.*cos( m(ii)*self.crdnt.theta );
                        end
                    end
                case 'Belkasim'
                    cnt = 0;
                    for ii = 0 : self.n.max
                        cnt = cnt + ii;          % count cumulative quantity
                        if mod(ii, 2) == 0
                            [~, rn] = self.Belkasim( ii, 0 );
                            for jj = 1 : (ii/2 + 1)           % ii/2 + 1 => even: m, m-2,..., 0
                                self.zernSet.norm( :, :, (cnt+jj) )...
                                    = rn(:, :, jj).*cos( m(cnt+jj)*self.crdnt.theta );
                                if jj == (ii/2 + 1)           % m = 0 not compute twice
                                    break;
                                end
                                if (cnt+ii+2-jj) <= (self.j.max+1)
                                    self.zernSet.norm( :, :, (cnt+ ii+2-jj) )...
                                        = rn(:, :, jj).*sin( m(cnt+ ii+2-jj)*self.crdnt.theta );
                                end
                            end
                        else
                            [~, rn] = self.Belkasim( ii, 1 );
                            for jj = 1 : (ii+1)/2           % (ii+1)/2 => odd: m, m-2,..., 1
                                self.zernSet.norm( :, :, (cnt+jj) )...
                                        = rn(:, :, jj).*cos( m(cnt+jj)*self.crdnt.theta );
                                if (cnt+ii+2-jj) <= (self.j.max+1)
                                    self.zernSet.norm( :, :, (cnt+ii+2-jj) )...
                                        = rn(:, :, jj).*sin( m(cnt+ii+2-jj)*self.crdnt.theta );
                                end
                            end
                        end
                    end
                otherwise
                    error('ZernikePolynomial::computeZernSet,no this method, %s!\n', self.method );
            end
        end
    end
    
    %   ___                           _ ___          _                       _
    %  | __|__ _ ___ __ ____ _ _ _ __| | _ ) __ _ __| |____ __ ____ _ _ _ __| |
    %  | _/ _ \ '_\ V  V / _` | '_/ _` | _ \/ _` / _| / /\ V  V / _` | '_/ _` |
    %  |_|\___/_|  \_/\_/\__,_|_| \__,_|___/\__,_\__|_\_\ \_/\_/\__,_|_| \__,_|
    methods
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function self = ZernikePolynomial( siz, varargin )
            % constructor
            % 
            % size: an array has 2 elements, [rows, cols]
            %
            p = inputParser;
            p.addRequired(  'size',               @isnumeric );
            p.addParameter( 'n',       10,        @isnumeric );
            p.addParameter( 'scale',   siz,       @isnumeric );
            p.addParameter( 'dimeter', siz,       @isnumeric );
            p.addParameter( 'method', 'Belkasim', @ischar );
            p.parse( siz, varargin{:} );
            self@ZernikeSetting( 'ZernikePolynomial', 'n', p.Results.n );
            updateCoordinate( self, max( p.Results.size ), p.Results.scale, p.Results.dimeter );
            self.method = p.Results.method;
            resetZernSet( self )
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function startZernike( self, mode )
            % compute zernike set
            %
            switch mode
                case 'normal'
                    self.computeZernSet(  );
                case 'quasi'
                    self.computeQuasiZernSet(  );
                case 'all'
                    self.computeZernSet(  );
                    self.computeQuasiZernSet(  );
                otherwise
                    error( 'ZernikePolynomial::startZernike, no this mode.\n' );
            end
        end
        %%%%%%%%%%%%%%%%%%%%%%%  Arguments parts %%%%%%%%%%%%%%%%%%%%%%%%%%
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setN( self, n )
            % set n
            % 
            self.resetN( n );
            if ~isempty( self.zernSet.norm ) || ~isempty( self.zernSet.quasi )
                self.resetZernSet(  );
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setCoordinate( self, siz, scale )
            % reset coordnate
            %
            % size: [ rows, cols ]
            %
            self.updateCoordinate( max( siz ), scale, self.crdnt.dim );
            if ~isempty( self.zernSet.norm ) || ~isempty( self.zernSet.quasi )
                self.resetZernSet(  );
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setDimeter( self, dim )
            % set dimeter of circle
            % 
            self.updateCoordinate( self.crdnt.size, self.crdnt.scale, dim );
            if ~isempty( self.zernSet.norm ) || ~isempty( self.zernSet.quasi )
                self.resetZernSet(  );
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -  
        function selectMethod( self, name )
            % select a method to compute Rnm
            % 
            list = { 'Direct', 'Belkasim' };
            for k = 1 : length( list )
                if strcmp( name, list{k} )
                    self.method = name;
                    if ~isempty( self.zernSet.norm ) || ~isempty( self.zernSet.quasi )
                        self.resetZernSet(  );
                    end
                    return;
                end
            end
            error( 'ZernikePolynomial::selectMethod, no this method, %s', name);
        end
        %%%%%%%%%%%%%%%%%%%%%%%  Tool parts %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function rho = getRho( self )
            % get the rho of zernike coordinate
            % 
            rho = self.crdnt.rho;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function znm = Znm( self, n, m, mode )
            % generate single Znm in n, m
            % 
            switch mode
                case 'normal'
                    if ~isempty( self.zernSet.norm )
                        indx = self.nm2j( n, m );
                        znm = self.zernSet.norm( :, :, indx );
                    else
                        if m < 0
                            znm = self.Rnm( n, m ).*sin( abs( m )*self.crdnt.theta );
                        else
                            znm = self.Rnm( n, m ).*cos( m*self.crdnt.theta );
                        end
                    end
                case 'quasi'
                    if ~isempty( self.zernSet.quasi )
                        indx = self.nm2j( n, m );
                        znm = self.zernSet.quasi( :, :, indx );
                    else
                        znm = self.Rnm( n, m ).*exp( m*self.crdnt.theta );
                    end
                otherwise
                    error( 'ZernikePolynomial::Znm, no this mode, %s!\n', mode );
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function poly = polynomail( self, x, mode )
            % generate zernike polynomail matrix
            % x = array, 1 dimension
            % 
            % Translate matrix to array
            x_siz = size( x );
            if ( x_siz(1) == 1 ) || ( x_siz(2) == 1 )
                x_len = max( x_siz );
            else
                x = self.coefTransform( x, 'isMtrx', true );
                x_len = length( x );
            end
            x = x(:);                          % translate to x = [rows, 1]
            if x_len > self.j.max
                fprintf( 2, 'warning: \n');
                fprintf( 'Length of x is larger than longest length.\n' );
                fprintf( 'Trancate it to the longest length, %d\n', self.j.max );
                x = x(1 : self.j.max);
            else
                x((self.j.max), 1) = 0;  % expand x to rows=(self.j.max+1), cols=1
            end
            % 
            % Select mode
            switch mode
                case 'normal'
                    if isempty( self.zernSet.norm )
                        self.computeZernSet( );
                    end
                    zernikeSet = @(x) self.zernSet.norm( :, :, x );
                case 'quasi'
                    if isempty( self.zernSet.quasi )
                        self.computeQuasiZernSet( );
                    end
                    zernikeSet = @(x) self.zernSet.quasi( :, :, x );
                otherwise
                    error( 'ZernikePolynomial::polynomail, no this mode, %s!\n', mode );
            end
            %
            poly = zeros( self.crdnt.size );
            for ii = 1 : self.j.max
                if x(ii) ~= 0
                    poly = poly + x(ii)*zernikeSet( ii );
                end
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function mo = getMoment( self, poly, n, m, mode )
            % get moment from poly
            %
            switch mode
                case 'normal'
                    if m ~= 0
                        factor = 2;
                    else
                        factor = 1;
                    end
                    znm = factor*self.Znm( n, m, mode );
                case 'quasi'
                    znm = conj( self.Znm( n, m, mode ) );
%                     znm = self.Znm( n, -m, mode );  % Needing conjugate Znm
                otherwise
                    error( 'ZernikePolynomial::getMoment, no this mode, %s!\n', mode );
            end
            circ                  = self.crdnt.object_mask;
            circ(isnan( circ ))   = 0;
            % count the numbers of no zeros zone in circle
            cnt                   = nnz( circ ) + 1;
            prdu                  = poly.*znm;
            prdu( isnan( prdu ) ) = 0;
            mo                    = (n + 1)/cnt*sum( prdu(:) );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function coef = getMomentSet( self, poly, mode, varargin )
            % Get zernike moment matrix from polynormail
            % 
            p = inputParser;
            p.addParameter( 'number',    self.j.max, @isnumeric );
            p.addParameter( 'isoutMtrx', false,      @islogical );
            p.parse( varargin{:} );
            num = p.Results.number;
            %
            % Determine the number of Zernike Set
            if num > self.j.max
                if num ~= self.j.max
                    fprintf( 2, 'warning: \n');
                    fprintf( 'Number is larger than longest length.\n' );
                    fprintf( 'Trancate it to the longest length, %d\n', self.j.max );
                end 
                j = self.j.max;
            else
                n         = self.j2nm( num );
                j         = self.nm2j( n, n );
                if j ~= num
                    fprintf( 'The input %d success!\n', num );
                    fprintf( 'But not this selection! amend to %d, according to input %d\n',...
                          j, num );
                end
            end
            %
            % Determine the mode of Zernike Set( In order to not add extra
            % computation, we write the same code again.)
            circ                 = self.crdnt.object_mask;
            circ(isnan( circ ))  = 0;
            % count the numbers of no zeros zone in circle
            cnt                  = nnz( circ ) + 1;
            coef                 = zeros( 1, j );
            switch mode
                case 'normal'
                    if isempty( self.zernSet.norm )
                        self.computeZernSet( );
                    end
                    zernikeSet = self.zernSet.norm;
                    factor = (self.m.array( 1:j ) ~= 0) + 1;
                case 'quasi'
                    if isempty( self.zernSet.quasi )
                        self.computeQuasiZernSet( );
                    end
                    zernikeSet = conj( self.zernSet.quasi );
                    factor     = ones( 1, j );
                otherwise
                    error( 'ZernikePolynomial::getMomentMtrx, no this mode, %s!\n', mode );
            end
            %
            % Compute Zernike moment matrix
            n = self.n.array( 1:j );
            for k = 1 : j
                prdu    = factor(k).*poly.*zernikeSet(:, :, k);
                prdu( isnan( prdu ) ) = 0;
                coef(k) = (n(k) + 1)/cnt*sum( prdu(:) );
            end
            %
            % Output coef matrix
            if p.Results.isoutMtrx
                coef = self.coefTransform( coef, 'isMtrx', false );
            end
        end
    end
    
end