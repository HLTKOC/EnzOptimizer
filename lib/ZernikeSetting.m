% 这是一个 handle 类：对象按引用传递，方法里改 self.xxx 会直接改对象本身。
classdef ZernikeSetting < handle
    %
    % Description
    % -----------
    % 
    % -----------
    %
    properties ( Access = protected, Hidden = false)
        object          % object using the class, ZernikeSetting
                             
        projection      % projection.to_array:form matrix to array
                        % for example, n.matrix(projection) = n.array
                        %
                        % projection.neg_remov: remove negetive part in an
                        % array. for example, m.array --> m.array_abs   
    end
    
    properties ( SetAccess = protected, Hidden = true)
        n               % n.max:              maximun in argument, n
                        % n.array
                        % n.matrix:           display form, n
                        
        m               % m.max:              maximun in argument, m
                        % m.array
                        % m.matrix:           display form, m
                        
        j               % j.max:              maximun in argument, j
                        % j.array
                        % j.matrix:           display form, j 
    end
    
    methods(Access = private, Hidden = true)
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        % 初始化对象内部的所有 Zernike 索引映射表
        function updateParameter( self, n )
            % update the parameters in class, ZernikeSetting
            % 
            % Step 1: Get value of n, m, j
            % 确定 n.max、j.max、m.max 并打印信息
            self.n.max = n;
            self.j.max  = self.nm2j( self.n.max, self.n.max );
            self.m.max    = self.n.max;
            fprintf( '%s: \n', self.object );
            fprintf( '\t\tn:%4d \t\tNumber:%4d \n', self.n.max, self.j.max );
            %
            % Step 2: Get matrix of n, m, j
            self.j.matrix = zeros(self.n.max + 1);
            self.n.matrix = zeros(self.n.max + 1);
            cnt           = 0;
            for ii = 1 : (self.n.max + 1)
                for jj = 1 : ii
                    cnt              = cnt + 1;
                    if cnt > self.j.max 
                        break; 
                    end
                    self.j.matrix(ii, jj) = cnt;
                    self.n.matrix(ii, jj) = ii - 1;
                end
            end
            self.j.matrix(self.j.matrix == 0) = nan;
            self.n.matrix(self.n.matrix == 0) = nan;
            self.n.matrix(1)             = 0;
            self.m.matrix                = 2*(self.j.matrix - 1) ...
                                         - self.n.matrix.*(self.n.matrix + 2);
            %
            % Step 3: Get array of n, m, j and projection
            self.projection.to_array = 1;
            for ii = 1 : self.n.max
                intx    = find(self.n.matrix == ii);
                self.projection.to_array...
                        = [self.projection.to_array, reshape(intx, 1, length(intx(:)))];
            end
            self.j.array = self.j.matrix(self.projection.to_array);
            self.n.array = self.n.matrix(self.projection.to_array);
            self.m.array = self.m.matrix(self.projection.to_array);
            % 记录非负 m 的位置
            self.projection.neg_remov = find( self.m.array >= 0);
        end
    end
    
    methods(Access = protected, Hidden = true)
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        % 给定 j 的索引数组，返回对应 n/m
        function [array_n, array_m] = nmSearch( self, array_index )
            % get new array, n and m according index array
            %
            if max(array_index) > self.j.max
                fprintf('Index, %d is not exit!\n', max(array_index));
                error('%s::nmSearch, Terminate program!\n', self.object );
            end
            array_n = self.n.array(array_index);
            array_m = self.m.array(array_index);
        end  
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        % 重新设置 n.max 并重建全部映射
        function resetN( self, n )
            % reset n
            % 
            if n < 0 || n ~= fix( n )
                error( '%s::resetN, n must be > 0 and integer.', self.object);
            end
            self.n.max = n;
            self.j.max = self.nm2j( n, n );
            self.updateParameter( self.n.max );
        end
    end
    
    methods
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function self = ZernikeSetting( name, varargin )
            % Constructor
            % 
            p = inputParser;
            p.addRequired(  'name',      @ischar)
            p.addParameter( 'n',    10,  @isnumeric );
            p.parse( name, varargin{:} );
            self.object = p.Results.name;
            updateParameter( self, p.Results.n );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        %根据object输出
        function showConstParameters( self, object, mode )
            % show constant parameters
            %
            switch ( object )
                case 'j'; obj_form( self.j );
                case 'n'; obj_form( self.n );
                case 'm'; obj_form( self.m );
                otherwise
                    error('not this obj!');
            end
            %
            % inner function
            function obj_form( x )
                switch ( mode )
                    case 'max';     disp(x.max);
                    case 'array';   disp(x.array);
                    case 'matrix';  disp(x.matrix);
                    otherwise
                        error('not this form!');
                end
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        % 向量转矩阵，矩阵转向量对应
        function out = coefTransform( self, x, varargin )
            % transform x, an array to matrix represent or transform matrix
            % to array
            % 
            % x: array + 'isMtrx': false ----> res: matrix
            % x: matrix + 'isMtrx': true ----> res: array
            %
            p = inputParser;
            p.addRequired( 'x', @isnumeric );
            p.addParameter( 'isMtrx', false, @islogical );
            p.parse( x, varargin{:} );
            % 如果是矩阵，下三角拼接到out数组也就是向量
            if p.Results.isMtrx
                x_siz = size( p.Results.x );
                for k = 1 : x_siz
                    if k == 1
                        out =  p.Results.x(1, 1);
                    else
                        out  = [ out, p.Results.x(k, 1:k) ]; %#ok<AGROW>
                    end
                end
            else
            % 如果是向量也就是数组
                x_len = length( p.Results.x );
                x     = p.Results.x;
                if x_len >= self.j.max
                    if x_len ~= self.j.max
                        fprintf( 2, 'warning: \n');
                        fprintf( 'Length of x is larger than longest length.\n' );
                        fprintf( 'Trancate it to the longest length, %d\n', self.j.max );
                        x     = x(1 : self.j.max);
                    end
                    if isreal( x )
                        out = self.j.matrix;
                    else
                        out = self.j.matrix + 1i*self.j.matrix;
                    end
                    out(self.projection.to_array) = x;
                else
                    if isreal( x )
                        out = self.j.matrix;
                    else
                        out = self.j.matrix + 1i*self.j.matrix;
                    end
                    x(1, self.j.max)              = 0;           % extend x
                    out(self.projection.to_array) = x; 
                    n_max                         = self.j2nm( x_len );
                    if n_max < self.n.max
                        for k = 1 : (self.n.max - n_max)
                            out(self.n.max+2-k, :) = [];
                            out(:, self.n.max+2-k) = [];
                        end
                    end
                end  
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        %生成一个全零的系数向量，然后把 (𝑛,𝑚)(n,m) 对应的位置填成 value。
        function out = setCoef( self, n, m, value, toMtrx )
            % Setting the value in (n, m) 
            % 'toMtrx': false or ture
            % 
            pos = self.nm2j( n, m );
            out = zeros( 1, self.j.max );
            out(pos) = value;
            if toMtrx
                out = self.coefTransform( out );
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        % 索引变为二维形式
        function [n, m] = j2nm( ~, j ) 
            % aim to get n, m from j, begin at 1
            %
            cnt = 0;
            N = 0;
            while N < j
                cnt = cnt + 1;
                N = N + cnt;
            end
            n = cnt - 1;
            m = 2*(j - 1) - n*(n + 2);
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        %二维转一维找三角矩阵索引，0为中间https://blog.csdn.net/m0_49318917/article/details/132572174
        function j = nm2j( ~, n, m )
            % aim to get j from n, m
            %
            if mod( n - m, 2 ) ~= 0 
                error('%s::nm2j, n - m must be even.\n', self.object );
            elseif m > n
                error('%s::nm2j, m must be smaller than n!\n', self.object );
            end
            j = (n*(n + 2) + m)/2 + 1;                         % begin at 1
        end
    end
    
end