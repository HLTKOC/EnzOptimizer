classdef ExtendZernike < ZernikeSetting
    %
    % Description
    % -----------
    % 
    % -----------
    %
    properties ( Access = private, Hidden = false)
        z               % z: normalal defocus distance(array)
        % 焦平面针孔直径
        pinhole         % pinhole  diameter in focul plane, unit/micro
        % lambda
        lambda          % wave length, unit/micron
        % 数值孔径 NA
        na              % na: numeric aperture   
        % 横向坐标归一化因子  轴向离焦归一化因子
        norm_factor     % norm_factor.r: x-y plane normlize factor
                        % norm_factor.z: z axis normlize factor                       
        % defocus 模式，一般是 'small' / 'large'
        mode_df         % mode_df: the way computing vnm, selected: normal and large
        % 计算模式，一般是 'fast' / 'accuracy'
        mode_cmp        % mode_cmp: the mode to computing vnm_xy, selected: fast and accuracy
                        %           'fast':  using interpolation to fast
                        %               obtain vnm_xy from vnm_r_theta
                        %           'accuacy': computing each pixel in x-y
                        %               domain and getting high precision
                        %               about vnm_xy
        % 级数截断项数（默认是 35）。用途：控制 Vnm 级数求和上限，越大越准但越慢。
        l_max           % constant parameter in computing vnm, in general 35
        
        
    end
    
    properties ( Access = private, Hidden = true )   
        projection_enz  % projection_enz: project crdnt.r.xy_array to x-y plane
    end

    properties ( SetAccess = private, Hidden = true)
        % ctrl+r注释，ctrl+t取消注释
        % 真实离焦
        z_actual        % actual defocus distance(1 dimension), unit/micro
        % 离焦数量
        z_len           % number of defocus image
        % pix.size图像尺寸（像素边长）pix.scale像素物理尺度（通常是 micron/px，或等价比例）。
        pix             % pix.size: pix number in picture, integer
                        % for example, if the size of picture is 256x256,
                        % object_pix.size = 256 
                        % 
                        % pix.scale: length of ccd picture, double
        
        crdnt_enz       % crdnt_enz.x: cartesian coordinate 将像素转为坐标的x坐标
                        % crdnt_enz.y: cartesian coordinate 将像素转为坐标的y坐标
                        %
                        % crdnt_enz.r.array: polar coordinate, r -> direct 
                        % crdnt_enz.r.matx:
                        % crdnt_enz.r.xy_matx: polar coordinate from x-y plane, martrix theta.xy_matx(i,j) = 第 (i,j) 个像素点的极角
                        % crdnt_enz.r.xy_array: polar coordinate from x-y plane, unique array 第 (i,j) 个像素点到中心的距离（在你 ENZ 的归一化坐标里）
                        %
                        % crdnt_enz.theta.array: polar coordinate, theta -> direct
                        % crdnt_enz.theta.matx
                        % crdnt_enz.theta.xy_matx: polar coordinate from x-y plane 
        
        vnm             % vnm.z_r_j: (z, rho, j)
                        % vnm.xy_z_j: (x, y, z, j)
                        
        enz_set         % enz_set: extend-zernike set, (x, y, z, j) in the rectangule coordinate,
                        % vnm(x, y).*exp(1i*m*theta)
        
        ny_set         % psi_set: extend-zernike set, (theta, r, z, j) in the polar coordinate, 
                       % vnm(theta, r).*exp(1i*m*theta)
        
    end
    
    %                     _          _   _
    %   __ _ _  _ __ _ __| |_ _ __ _| |_(_)__
    %  / _` | || / _` / _` | '_/ _` |  _| / _|
    %  \__, |\_,_\__,_\__,_|_| \__,_|\__|_\__|
    %     |_|
    %
    methods(Access = private, Hidden = true)
        %%%%%%%%%%%%%%%%%%%%%%%%%%  Basic part  %%%%%%%%%%%%%%%%%%%%%%%%%%%
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        % 负责 建立坐标系与半径索引映射，供后面计算 vnm、enz_set、ny_set 使用
        % 建坐标网格，极坐标
        function updateCoordinate( self, size, scale)
            % get crdnt, vnm, psi
            %
            if size <= 0 || size ~= fix( size )
                error( 'ExtendZernike: size of picture must be > 0 and integer.\n' );
            end
            if scale <= 0
                error( 'ExtendZernike: scale of pix must be > 0.\n' );
            end
            % 
            self.pix.size        = size;
            self.pix.scale       = scale;
            d                    = self.pix.scale*self.pix.size*self.norm_factor.r;
            x                    = linspace( d/2, -d/2, self.pix.size );
            y                    = linspace( -d/2, d/2, self.pix.size );   % rotate 90
            % x, y
            % 左上角像素坐标是 (2, -2)右下角像素坐标是 (-2, 2)
            [self.crdnt_enz.x, self.crdnt_enz.y]...
                            = meshgrid( x, y ); 
            % r.xy_matrix, theta.xy_matrix            
            [self.crdnt_enz.theta.xy_matx, self.crdnt_enz.r.xy_matx]...
                            = cart2pol( self.crdnt_enz.x, self.crdnt_enz.y );                   
            rho             = linspace( 0, d/2*sqrt( 2 ), (self.pix.size + 1) ); % bevel edge
            rho(1)          = [];    % remove r=0
            theta           = linspace( -pi, pi, (self.pix.size + 1) ); 
            theta(1)        = [];    % remove theta=-pi
            % crdnt_enz.r.array, crdnt_enz.r.array
            self.crdnt_enz.r.array...
                            = rho;
            self.crdnt_enz.theta.array...
                            = theta;
            % crdnt_enz.theta.matx, crdnt_enz.r.matx
            [self.crdnt_enz.r.matx, self.crdnt_enz.theta.matx]...
                            = meshgrid( self.crdnt_enz.r.array, self.crdnt_enz.theta.array );
            % crdnt_enz.r.xy_array
            [self.crdnt_enz.r.xy_array, ~, intx]...
                            = unique( reshape( self.crdnt_enz.r.xy_matx, 1, [] ) );
            % projection_enz            
            self.projection_enz = reshape( intx, [self.pix.size, self.pix.size] ); 
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function resetSettingState( self )
            % reset Computational Set state and prepare to compute
            % 
            self.vnm.z_r_j          = [];
            self.vnm.xy_z_j         = [];
            self.enz_set            = [];
            self.ny_set             = [];
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function vnm = dirVnm( self, r, n, m )
            % determine methods computing vnm
            %
            % select: 'normal', 'large'
            %
            switch self.mode_df
                case 'small'
                    vnm = ExtendZernike.Vnm( r, self.z, n, m, self.l_max );
                case 'large'
                    vnm = ExtendZernike.Vnm_large( r, self.z, n, m, self.l_max );
                otherwise
                    error( 'ExtendZernike::dirVnm, no this defocus mode, %s!\n', self.mode_df );
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        % 计算并缓存 vnm（带有 (相位因子），支持两种输出布局
        function computeVnmSet( self, name )
            % compute vnm set, (1i)^m*vnm
            %
            % name: 'vnm.z_r_j', 'vnm.xy_z_j'
            %
            % 只保留 m ≥ 0 的那些 Zernike 项
            n = self.n.array(self.projection.neg_remov);
            m = self.m.array(self.projection.neg_remov);
            len_j = length( self.projection.neg_remov );
            switch name 
                case 'vnm.z_r_j'
                    self.vnm.z_r_j = zeros( length( self.z ), self.pix.size, len_j );
                    for k = 1 : len_j
                        self.vnm.z_r_j(:, :,k) = 1i^m(k)*dirVnm( self, self.crdnt_enz.r.array, n(k), m(k) ); 
                    end
                case 'vnm.xy_z_j'
                    self.vnm.xy_z_j  = zeros( self.pix.size, self.pix.size, length( self.z ), len_j );
                    switch self.mode_cmp
                        case 'accuracy'
                            for k = 1 : len_j
                                vnm_xy = 1i^m(k)*dirVnm( self, self.crdnt_enz.r.xy_array, n(k), m(k) );
                                for i_z = 1 : self.z_len
                                    mid                           = vnm_xy(i_z, :);
                                    self.vnm.xy_z_j(:, :, i_z, k) = mid(self.projection_enz);
                                end
                            end
                        case 'fast'
                            self.vnm.z_r_j = zeros( length( self.z ), self.pix.size, len_j );
                            for k = 1 : len_j
                                self.vnm.z_r_j(:, :,k) = 1i^m(k)*dirVnm( self, self.crdnt_enz.r.array, n(k), m(k) );
                                for i_z = 1 : self.z_len
                                    mid = interp1( self.crdnt_enz.r.array, self.vnm.z_r_j(i_z, :,k), self.crdnt_enz.r.xy_array );
                                    self.vnm.xy_z_j(:, :, i_z, k) = mid(self.projection_enz);
                                end
                            end
                            self.vnm.xy_z_j( isnan( self.vnm.xy_z_j ) ) = 0;
                        otherwise
                            error( 'ExtendZernike::computeVnmSet, not this computation mode, %s!\n', self.mode_cmp );
                    end
                otherwise
                    error( 'ExtendZernike::computeVnmSet, no this defocus mode, %s!\n', name );
            end 
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        % 实现了将二维矩阵从矩形坐标系转换到极坐标系的功能
        function out = rect2polar2D( self, rect )
            % convert I_x_y to I_theta_r
            %
            out             = griddata(self.crdnt_enz.r.xy_matx, self.crdnt_enz.theta.xy_matx,...
                      rect, self.crdnt_enz.r.matx, self.crdnt_enz.theta.matx, 'cubic'); % nearest
            mid             = griddata(self.crdnt_enz.r.xy_matx, self.crdnt_enz.theta.xy_matx,...
                      rect, self.crdnt_enz.r.matx, self.crdnt_enz.theta.matx, 'nearest'); 
            nan_in_out      = isnan( out );
            out(nan_in_out) = mid(nan_in_out);
            %
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        % 从 “只含 m≥0 的 Vnm” 拼出 “含 ±m 的完整 ENZ 基函数”
        function computeEnzSet( self )
            % generate Extend-Zernike set, enz_set
            %
            if isempty( self.vnm.xy_z_j )
                self.computeVnmSet( 'vnm.xy_z_j' );
            end
            self.enz_set = zeros( self.pix.size, self.pix.size, self.z_len, self.j.max );
            m            = self.m.array(self.projection.neg_remov);
            cnt_vnm      = 0;
            cnt_enz      = 0;
            for ii = 0 : self.n.max
                cnt_enz = cnt_enz + ii;     % count cumulative quantity in enz_set, n=0 --> j=1
                if mod( ii, 2 ) == 0
                    cnt_vnm = cnt_vnm + ii/2; % count cumulative quantity in vnm
                    for jj = 1 : (ii/2 + 1)
                        e_indx = exp( 1i*m(cnt_vnm+jj)*self.crdnt_enz.theta.xy_matx );
                        self.enz_set(:, :, :, (cnt_enz+ii/2+jj))...
                               = self.vnm.xy_z_j(:, :, :, (cnt_vnm+jj)).*e_indx;
                        if jj ~= 1
                            self.enz_set(:, :, :, (cnt_enz+ii/2+2-jj))...
                                 = self.vnm.xy_z_j(:, :, :, (cnt_vnm+jj)).*conj( e_indx );
                        end
                    end
                else
                    cnt_vnm = cnt_vnm + (ii - 1)/2 + 1; % count cumulative quantity in vnm
                    for jj = 1 : (ii + 1)/2
                        e_indx = exp( 1i*m(cnt_vnm+jj)*self.crdnt_enz.theta.xy_matx );
                        self.enz_set(:, :, :, (cnt_enz+(ii+1)/2+jj))...
                               = self.vnm.xy_z_j(:, :, :, (cnt_vnm+jj)).*e_indx;
                        self.enz_set(:, :, :, (cnt_enz+(ii+1)/2+1-jj))...
                               = self.vnm.xy_z_j(:, :, :, (cnt_vnm+jj)).*conj( e_indx );
                    end
                end
            end
            self.enz_set = 2*self.enz_set;
            %
            % After getting EnzSet, it is not necessary to retain vnm.xy_z_j 
            % and release the space.
            self.vnm.xy_z_j = [];
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        % 极坐标下的ENZ 基函数
        function computeNySet( self )
            % generate Extend-Zernike set, ny_set
            %
            if isempty( self.vnm.z_r_j )
                self.computeVnmSet( 'vnm.z_r_j' );
            end
            self.ny_set = zeros( self.pix.size, self.pix.size, self.z_len, (self.j.max+1) );
            m           = self.m.array(self.projection.neg_remov);
            cnt_vnm     = 0;
            cnt_enz     = 0;
            for ii = 0 : self.n.max
                cnt_enz = cnt_enz + ii;     % count cumulative quantity in enz_set, n=0 --> j=1
                if mod( ii, 2 ) == 0
                    cnt_vnm = cnt_vnm + ii/2; % count cumulative quantity in vnm
                    for jj = 1 : (ii/2 + 1)
                        e_indx   = exp( 1i*m(cnt_vnm+jj)*self.crdnt_enz.theta.matx );
                        vnm_matx = repmat( permute(self.vnm.z_r_j(:, :, (cnt_vnm+jj)),...
                                    [3, 2, 1]), [self.pix.size, 1, 1] );
                        self.ny_set(:, :, :, (cnt_enz+ii/2+jj))...
                                 = vnm_matx.*e_indx;
                        if jj ~= 1
                            self.ny_set(:, :, :, (cnt_enz+ii/2+2-jj)) = vnm_matx.*conj( e_indx );
                        end
                    end
                else
                    cnt_vnm = cnt_vnm + (ii - 1)/2 + 1; % count cumulative quantity in vnm
                    for jj = 1 : (ii + 1)/2
                        e_indx   = exp( 1i*m(cnt_vnm+jj)*self.crdnt_enz.theta.matx );
                        vnm_matx = repmat( permute(self.vnm.z_r_j(:, :, (cnt_vnm+jj) ),...
                                    [3, 2, 1]), [self.pix.size, 1, 1]);
                        self.ny_set(:, :, :, (cnt_enz+(ii+1)/2+jj))...
                                 = vnm_matx.*e_indx;
                        self.ny_set(:, :, :, (cnt_enz+(ii+1)/2+1-jj))...
                                 = vnm_matx.*conj( e_indx );
                    end
                end
            end
            self.ny_set = 2*self.ny_set;
            %
            % Because the place such as ENZ phase retrieval function need
            % to use vnm.z_r_j, we do not release the space here.
        end
    end

    %   ___                           _ ___          _
    %   _l
    %  | __|__ _ ___ __ ____ _ _ _ __| | _ ) __ _ __| |____ __ ____ _ _ _ __| |
    %  | _/ _ \ '_\ V  V / _` | '_/ _` | _ \/ _` / _| / /\ V  V / _` | '_/ _` |
    %  |_|\___/_|  \_/\_/\__,_|_| \__,_|___/\__,_\__|_\_\ \_/\_/\__,_|_| \__,_|
    methods 
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function self = ExtendZernike( z, varargin )
            % constructor
            %
            p = inputParser;
            p.addRequired(  'z',                     @isnumeric );
            p.addParameter( 'n',            10,      @isnumeric );
            p.addParameter( 'pinhole',      0,       @isnumeric ); % default no pinhole
            p.addParameter( 'lambda',       0.2,     @isnumeric );
            p.addParameter( 'na',           0.5,     @isnumeric );
            p.addParameter( 'pixSize',      100,     @isnumeric );
            p.addParameter( 'pixScale',     0.01,    @isnumeric );
            p.addParameter( 'defocusMode', 'large',  @ischar );
            p.addParameter( 'computeMode', 'fast',   @ischar );
            p.addParameter( 'l_max',        35,      @isnumeric );
            p.parse( z, varargin{:} );
            self@ZernikeSetting( 'ExtendZernike', 'n', p.Results.n );
            self.z_actual       = p.Results.z;
            self.pinhole        = p.Results.pinhole;
            self.lambda         = p.Results.lambda;
            self.na             = p.Results.na;
            self.pix.size       = p.Results.pixSize;
            self.pix.scale      = p.Results.pixScale;
            self.mode_df        = p.Results.defocusMode;
            self.mode_cmp       = p.Results.computeMode;
            self.l_max          = p.Results.l_max;
            % 计算归一化因子 norm_factor
            self.norm_factor.r  = 2*pi*(self.na/self.lambda);     % add 2*pi here
            self.norm_factor.z  = 2*pi/self.lambda*(1 - sqrt( 1 - self.na^2));
            %
            % by using a complex defocus parameter, the finite diameter is taken into account.
            ap                  = self.norm_factor.r*self.pinhole/2; % pinhole aperture
            d                   = 1/8*ap^2 + 1/384*ap^4 + 1/10240*ap^6;
            self.z              = self.z_actual*self.norm_factor.z + 1i*d;
            self.z_len          = length( self.z );
            %
            % update coordinate
            updateCoordinate( self, self.pix.size, self.pix.scale ); 
            % Prepare empty set
            resetSettingState( self );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function startExtendZernike( self, varargin )
            % compute neither vnm or psi, or both
            % default compute both vnm and psi
            %
            % 'set': enz_set, ny_set, all
            %
            p = inputParser;
            p.addOptional( 'set', 'all', @ischar );
            p.parse( varargin{:} );
            switch p.Results.set
                case 'enz_set'
                    self.computeEnzSet( );
                case 'ny_set'
                    self.computeNySet( );
                case 'vnm_z_r_j'
                    if isempty( self.vnm.z_r_j )
                        self.computeVnmSet( 'vnm.z_r_j' );
                    end
                case 'all'
                    self.computeEnzSet( );
                    self.computeNySet( );
                otherwise
                    error( 'ExtendZernike::startExtendZernike, no this option, %s!\n', p.Results.set );
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function enz_set = enzSet( self )
            % output enz_set
            % 
            if isempty( self.enz_set )
                self.computeEnzSet( );
            end
            enz_set = self.enz_set;
        end
        %%%%%%%%%%%%%%%%%%%%%%%  Setting  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setDefocusInterval( self, z )
            % set defocus interval, z is array about symmetry of origin
            % 
            self.z_actual = z;
            ap            = self.norm_factor.r*self.pinhole/2; % pinhole aperture
            d             = 1/8*ap^2 + 1/384*ap^4 + 1/10240*ap^6;
            self.z        = self.z_actual*self.norm_factor.z + 1i*d;
            self.z_len          = length( self.z );
            % Prepare empty set
            if ~isempty( self.vnm.z_r_j ) || ~isempty( self.vnm.xy_z_j )
                self.resetSettingState(  );
            end               
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setN( self, n )
            % set n
            % 
            self.resetN( n );
            % Prepare empty set
            if ~isempty( self.vnm.z_r_j ) || ~isempty( self.vnm.xy_z_j )
                self.resetSettingState(  );
            end   
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setCoordinate( self, size, pix_scale )
            % set the coordinate of intensity picture
            % 
            if (mod( size, 2 ) ~= 0) || (size <= 0)
                error( 'ExtendZernike::setCoordinate, size should be even and nonegetive.\n' );
            end
            self.updateCoordinate( size, pix_scale );   % get crdnt_enz
            % Prepare empty set
            if ~isempty( self.vnm.z_r_j ) || ~isempty( self.vnm.xy_z_j )
                self.resetSettingState(  );
            end              
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setLen( self, na, lambda )
            % reset constant arguments in Exten-Zernike class
            %
            if (na <= 0) || (na > 0.6)
                error( 'ExtendZernike::setNA, this class simulate the scalar case which 0 <na< 0.6.\n' );
            end
            self.lambda         = lambda;
            self.na             = na;
            self.norm_factor.r  = self.lambda/(2*pi*self.na);
            self.norm_factor.r  = 2*pi*(self.na/self.lambda);       % add 2*pi here
            self.norm_factor.z  = 2*pi/self.lambda*(1 - sqrt( 1 - self.na^2));
            %
            % by using a complex defocus parameter, the finite diameter is taken into account.
            ap                  = self.norm_factor.r*self.pinhole/2;% pinhole aperture
            d                   = 1/8*ap^2 + 1/384*ap^4 + 1/10240*ap^6;
            self.z              = self.z_actual*self.norm_factor.z + 1i*d;
            % Prepare empty set
            if ~isempty( self.vnm.z_r_j ) || ~isempty( self.vnm.xy_z_j )
                self.resetSettingState(  );
            end                               
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setPinhole( self, diam )
            % Setting dimameter of pinhole in focual plane, unit/micron
            % 
            self.pinhole = diam;
            ap           = self.norm_factor.r*self.pinhole/2;% pinhole aperture
            d            = 1/8*ap^2 + 1/384*ap^4 + 1/10240*ap^6;
            self.z       = self.z_actual*self.norm_factor.z + 1i*d;
            % Prepare empty set
            if ~isempty( self.vnm.z_r_j ) || ~isempty( self.vnm.xy_z_j )
                self.resetSettingState(  );
            end  
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setDfMode( self, mode )
            % select method to compute Vnm, including 'normal', 'large'
            % 
            list = { 'small', 'large' };
            for k = 1 : length( list )
                if strcmp( mode, list{k} )
                    self.mode_df = mode;
                    if ~isempty( self.vnm.z_r_j ) || ~isempty( self.vnm.xy_z_j )
                        self.resetSettingState(  );
                    end  
                    return;
                end
            end
            error( 'ExtendZernike::setDfMode, no this method, %s.', mode );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setComputeMode( self, mode )
            % set mode to compute Vnm, including 'fast', 'accuracy'
            % 
            list = { 'accuracy', 'fast' };
            for k = 1 : length( list )
                if strcmp( mode, list{k} )
                    self.mode_cmp = mode;
                    if ~isempty( self.vnm.z_r_j ) || ~isempty( self.vnm.xy_z_j )
                        self.resetSettingState(  );
                    end  
                    return;
                end
            end
            error( 'ExtendZernike::setComputeMode, no this method, %s.', mode );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setApproximateParam( self, l_max )
            % set approximate parameters using in the approximation from
            % continuous integral to discrete sum in the computation of Vnm
            % 
            if l_max <= 0 || l_max ~= fix( l_max )
                error( 'ExtendZernike::setApproximateParam, l_max must be > 0 and integer.\n');
            end
            self.l_max = l_max;
            % Prepare empty set
            if ~isempty( self.vnm.z_r_j ) || ~isempty( self.vnm.xy_z_j )
                self.resetSettingState(  );
            end                   
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function showParameter( self, varargin )
            % show parameter in ExtendZernike class
            %
            p = inputParser;
            p.addOptional( 'name', 'all', @ischar );
            p.parse( varargin{:} );
            name = p.Results.name;
            param_name = { ...
                'z_actual', 'z', ...
                'n','j', ...
                'lambda', 'na', ...
                'pinhole', ...
                'pix_scale', 'pix_size', ...
                'defocusMode', 'computeMode', 'l_max', ...
                'norm_factor_radial', 'norm_factor_axial',...
                'all', ...
              };
             param = { ...
                self.z_actual, self.z, ...
                self.n.max, self.j.max, ...
                self.lambda , self.na,...
                self.pinhole, ...
                self.pix.scale, self.pix.size, ...
                self.mode_df, self.mode_cmp, self.l_max, ...
                self.norm_factor.r, self.norm_factor.z,...
              };
            for k = 1 : length(param_name)
                if strcmp( param_name{k}, name )
                    if strcmp( name, 'all' )
                        for ii = 1 : (length(param_name) - 1)
                            if isnumeric( param{ii} )
                                fprintf( '%s: ',  param_name{ii} );
                                x = param{ii};
                                for jj = 1 : length( x )
                                    fprintf( '%d\t ',  x(jj) );
                                end
                                fprintf( '\n' );
                            else
                                fprintf( '%s: %s\n',  param_name{ii}, param{ii} );
                            end
                        end
                    else
                        if isnumeric( param{k} )
                            fprintf( '%s: ',  param_name{k} );
                            x = param{k};
                            for jj = 1 : length( x )
                                fprintf( '%d\t ',  x(jj) );
                            end
                            fprintf( '\n' );
                        else
                            fprintf( '%s: %s\n',  param_name{k}, param{k} );
                        end
                    end
                    return;
                end
            end
            error( 'ExtendZernike::showParameter, no this parameter, %s!\n', name );
        end
        %%%%%%%%%%%%%%%%%%%%%%%  Tool parts  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        function u = getComplexAmplitude( self, x, mode )
            % get complex amplitude set in imaging domain
            % mode = 'rect', 'pol'
            % u: (x, y, z)
            %
            switch mode
                case 'rect'
                    if isempty( self.enz_set )
                        self.computeEnzSet( );
                    end
                    my_set = @(x) self.enz_set(:, :, :, x);
                case 'pol'
                    if isempty( self.ny_set )
                        self.computeNySet( );
                    end
                    my_set = @(x) self.ny_set(:, :, :, x);
                otherwise
                    fprintf( 'ExtendZernike::getComplexAmplitude, no this mode, %s!\n', mode );
                    fprintf( 'auto select "rect".\n' );
                    if isempty( self.enz_set )
                        self.computeEnzSet( );
                    end
                    my_set = @(x) self.enz_set(:, :, :, x);
            end
            %
            % Translate matrix to array
            x_siz = size( x );
            if ( x_siz(1) == 1 ) || ( x_siz(2) == 1 )
                x_len = max( x_siz );
            else
                x = self.coefTransform( x, 'isMtrx', true );
                x_len = length( x );
            end
            % 
            % Trancation x 
            if x_len > self.j.max
%                 x = x(:);                      % translate to x = [rows, 1]
                fprintf( 2, 'warning: \n');
                fprintf( 'Length of x is larger than longest length.\n' );
                fprintf( 'Trancate it to the longest length, %d\n', self.j.max );
                x = x(1 : self.j.max);
                x_len = self.j.max;
            end
            u = 0;
            for ii = 1 : x_len
                if x(ii) ~= 0
                    u = u + x(ii)*my_set(ii);
                end
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        function I = getIntensity( self, x, mode )
            % get intensity set in imaging domain
            %
            u = self.getComplexAmplitude( x, mode );
            I = u.*conj( u );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        function I = rect2polar( self, rect )
            % convert I_x_y_z to I_theta_r_z
            %
            I = zeros( size( rect ) );
            for k = 1 : length( self.z )
                I(:, :, k) = self.rect2polar2D( rect(:, :, k) );
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function beta = prjtBeta( self, x, isOutMtrx )
            % Project input arguments into the state that beta_00 is real.
            % the flag isOutMtrx, a bool argument, represents the output
            % formula, which true is matrix and flase is array.
            % 
            x = x(:);
            x0 = abs( x(1) );
            A = (real( x(1) ) - 1i*imag( x(1) ))/x0;
            beta = A*x.';
            if isOutMtrx
                beta = self.coefTransform( beta );
            end
        end
    end
    
    %   ___                           _ ___          _                       _
    %  | __|__ _ ___ __ ____ _ _ _ __| | _ ) __ _ __| |____ __ ____ _ _ _ __| |
    %  | _/ _ \ '_\ V  V / _` | '_/ _` | _ \/ _` / _| / /\ V  V / _` | '_/ _` |
    %  |_|\___/_|  \_/\_/\__,_|_| \__,_|___/\__,_\__|_\_\ \_/\_/\__,_|_| \__,_|
    methods(Static)
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function vnm = Vnm( r, f, n, m, L_max )
            % get vnm from r, z, n, m, no 2*pi because normalizal factor
            % have added 2*pi
            % 
            if m < 0 && mod(m, 2) ~= 0
               epsil_m = -1;
            else
               epsil_m = 1;
            end
            %
            % prepare
            m     = abs(m);
            p     = (n - m)/2;
            q     = (n + m)/2;
            f_len = length(f);
            %
            % function body
            vnm   = 0;
            [R, F] = meshgrid(r, f);
            for L = 1 : L_max
                j_z = (-2i*F./R).^(L-1)./R;
                sum_J = 0;
                for J = 0 : p
                    if (p - J) < L
                        u_lj  = Ulj(L, J);
%                         u_lj  = (-1)^p*(m+L+2*J)*nchoosek(m+J+L-1,L-1)*nchoosek(J+L-1,L-1)*nchoosek(L-1,p-J)/nchoosek(q+L+J,L)/L;
                        sum_J = sum_J + u_lj.*besselj( m + L + 2*J, r );
                    end
                end
                vnm = vnm + j_z.*repmat( sum_J, [f_len, 1] );
            end
            vnm  = epsil_m*vnm.*exp( 1i*F );
            %
            % inner function
            function out = Ulj(l, j)
                mid = 1;
                for ii = 1 : (l - 1)
                    mid = mid*(ii + j + m)*(ii + j)/(ii + j + q)/ii;
                end
                for ii = 1 : (p - j)
                    mid = mid*(l - ii)/ii;
                end
                out = (-1)^p*(m + l + 2*j)/(q + l + j)*mid;
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function Vnm = Vnm_large( r, f, n, m, k_max )
            % get vnm from n,m,z
            %
            if m < 0 && mod(m, 2) ~= 0
                epsil_m = -1;
            else
                epsil_m = 1;
            end
            m     = abs(m);
            p     = (n - m)/2;
            q     = (n + m)/2;
            f_len = length(f);
            %
            % function body
            sum_k      = 0;
            j_k_single = zeros(1, f_len);
            for k = 0 : k_max
                for i_f = 1 : f_len
                    j_k_single(i_f) = SphericalBesselk(k, 0.5*f(i_f));
                end
                %%%%%%%%%%%%%%  Summation of l  %%%%%%%%  (2)   %%%%%%%%%%%
                sum_l        = 0;
                for L = max ( [0, k - q, p - k] ) : k + p
                    %%%%%%%%%%  Generate w_kl  %%%%%%%%%  (3)   %%%%%%%%%%%
                    w_kl  = 0;
                    for s = 0 : p
                        f_m_ps     = f_m_ps_Func( m, p, s );
                        for t = 0 : min( k, s )
                            u      = k + s - 2*t;
                            if (u >= L) && (u <= L + m)
                                b_kst = b_kst_Func( k, s, t );
                                g_m_ul = g_m_ul_Func( m, u, L );
                                w_kl   = w_kl + f_m_ps*g_m_ul*b_kst;
                            end                          
                        end                       
                    end  %%%%%%%%%%%  (3)  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    sum_l = sum_l + (-1)^L*w_kl*besselj(m + 2*L + 1, r);
                end  %%%%%%%%%%%  (2)  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                [Sum_l, j_k] = meshgrid(sum_l, j_k_single);
                sum_k        = sum_k + (2*k + 1)*(1i)^k*j_k.*Sum_l;
            end  %%%%%%%%%%%  (1)  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            [ R, F ] = meshgrid( r, f );
            Vnm = epsil_m*exp( 1/2*1i*F ).*sum_k./R;
            %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
            function out = kronDelta(n, k)
                % Dirac delta function
                %
                if n == k
                    out = 1;
                else
                    out = 0;
                end
            end  
            %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
            function out = SphericalBesselk(k, z)
                % get spherical besseslk value
                %
                if z == 0
                    if k == 0
                        out = 1;
                    else
                        out = 0;
                    end
                else
                    out = sqrt(pi./(2*z)).*besselj(k + 0.5, z);
                end
            end        
            %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
            function out = f_m_ps_Func(m, p, s)
                % constant parameters, f_mps in the process of computing vnm
                %
                if m == 0
                    out = kronDelta(p, s);
                else
                    mid = 1;
                    for ii = 1 : m
                        mid = mid*(ii + p - s)*(ii + p + s)/ii/(ii + p);
                    end
                    out = ((-1)^(p - s))*(2*s + 1)*m/(p + s + 1)/(m + p - s)*mid;
                end
            end
            %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
            function out = g_m_ul_Func(m, u, l)
                % constant parameter, g_mul in the process of computing vnm
                %
                if m == 0
                    out = kronDelta(u, l);
                else
                    mid = 1;
                    for ii = 1 : (u - l)
                        mid = mid*(ii + m - u + l)/ii;
                    end
                    for ii = 1 : u
                        mid = mid*(ii + l)/(ii + m + l);
                    end
                    out = (m + 2*l + 1)/(m + u + l + 1)*mid;
                end
            end
            %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
            function out = b_kst_Func(k, s, t)
                % constant parameter, b_kst, in the process of computing
                % vnm
                %
                mid = 1;
                for ii = 1 : (k - t)
                    mid = mid*(ii + k - t)/ii;
                end
                for ii = 1 : k
                    mid = mid*(ii + s - t)^2/(ii + k + 2*(s - t))/(ii + 2*(s - t));
                end
                for ii = 1 : t
                    mid = mid*(ii + t)/ii;
                end
                out = (2*k + 2*s - 4*t + 1)/(2*k + 2*s - 2*t + 1)*mid;
            end                     
        end 
    end
    
end