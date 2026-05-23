classdef LinesearchWolfe < LinesearchSetting
    %
    % Description
    % -----------
    % 
    % -----------
    %
    properties (SetAccess = private, Hidden = true)
        method          % interpolation method, 'bisection', 'cubic', 'Quadratic', 'Quadratic2'
    end
    
    methods(Access = protected, Hidden = true)
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function [x, y] = swap( ~, x, y )
            % Swap two argument
            % 
            item = x;
            x = y;
            y = item;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function alpha = bisection( ~, L, R )
            % bisection
            % 
            alpha = (L.alpha + R.alpha)/2;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function alpha = minQuadratic( ~, L, R )
            % a quadratic interpolating L.f, L.Df, R.f
            % 
            if L.alpha > R.alpha
                [L, R] = self.swap( L, R );
            end
            p     = L.Df*R.alpha^2;
            q     = R.f - L.f - L.Df*R.alpha;
            alpha = -0.5*p/q;
            % 
            % alpha over [L.alpha,R.alpha], quadratic interpolation fails,
            % set alpha = (R.alpha + L.alpha)/2
            if alpha < L.alpha || alpha > R.alpha
                alpha = (L.alpha + R.alpha)/2;
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function alpha = minCubic( ~, L, R )
            % minimum of a cubic, L.f, L.Df, R.f, R.Df
            %
            % L and R: contains the value, alpha, f(value), Df(first derivative)
            % 
            if L.alpha > R.alpha
                [L, R] = self.swap( L, R );
            end
            h = R.alpha - L.alpha;
            d1 = L.Df + R.Df - 3*(R.f - L.f)/h;
            d2 = sqrt( d1^2 - L.Df*R.Df );
            p     = R.Df + d2 - d1;
            q     = R.Df - L.Df + 2*d2;
            alpha = R.alpha - h*p/q;
            % 
            % alpha over [L.alpha,R.alpha], cubic interpolation fails,
            % set alpha = (R.alpha + L.alpha)/2
            if alpha < L.alpha || alpha > R.alpha
                alpha = (L.alpha + R.alpha)/2;
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function alpha = dirInterpolate( self, L, R )
            % select interpolation method
            % 
            switch self.method
                case 'bisection'
                    alpha = self.bisection( L, R );
                case 'Quadratic'
                    alpha = self.minQuadratic( L, R );
                case 'cubic'
                    alpha = self.minCubic( L, R );
                otherwise
                    error( 'LinesearchWolfe::dirInterpolate, no this method, %s.\n', self.method );
            end
        end
    end
    
    methods(Access = private, Hidden = true)
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function [node, isok] = zoom( self, L, H )
            % Shrink interval, [ L, H ], to find a acceptable step length.
            % Here, the name of L or H depend on the value of X.f, which
            % have H.f > L.f but may not have H.alpha > L.alpha.
            % 
            % node: containing alpha, f(alpha), f'(alpha)
            % isok: represents the state line search algorithm.
            %       (1: success, 0: fail)
            % 
            iter = 0;
            while true
                alpha_j = self.dirInterpolate( L, H );
                node = self.getPoint( alpha_j );
                % 
                % zoom fail
                if node.alpha < self.alpha_min
                    isok = 0;
                    fprintf( '\nLinesearchWolfe::zoom, can not find length step!\n' );
                    return;
                end
                % 
                % judge the position invoking function, zoom and decide the
                % direction shriking alpha
                if ~self.isArmijo( node ) || ( (node.f >= L.f) && (abs(node.alpha-L.alpha)>1e-5) )
                    H = node;
                else
                    %
                    % satisfy Armijo and strong wolfe condition, break
                    if self.isStrongWolfe( node )
                        isok = 1;
                        return;
                    end
                    % 1. (H.alpha > L.alpha) => H.f < L.f and node.Df > 0
                    %    confirm that invoke zoom( h, l ) in getStrongWolfe
                    %    so replace L here
                    % 2. (R.alpha < L.alpha) => R.f > L.f and node.Df < 0
                    %    [ node.f, L.f ] is larger than [ node.f, R.f ] but
                    %    interval alpha is smaller.
                    if node.Df*( H.alpha - L.alpha) >= 0
                        H = L;
                    end
                    L = node;
                    if abs(node.alpha-L.alpha)<1e-5
                        iter = iter + 1;
                    end
                    if iter > 2
                        isok = 2;
                        return;
                    end
                end
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function [node, isok] = search( self, alpha_guess )
            % Find node satisfying Wolfe conditon.
            % Firstly, function find an interval which contains an acceptable
            % area. Then, it invokes zoom to get an acceptable step.
            % 
            % isok: represents the state line search algorithm.
            %       (1: success, 0: fail)
            % 
            L    = self.Point0;
            iter = 1;
            while alpha_guess < self.alpha_max
                node    = self.getPoint( alpha_guess );
                %
                % 1. Break Arimijo condition
                % 2. As L satisfy Arimijo condition and L.Df < 0, if node
                %    do not satisty Armijo condition or node.f >= L.f, it
                %    means that it has an acceptable step in the interval,
                %    [ L, node ]
                if ~self.isArmijo( node ) || ( node.f >= L.f && iter > 1 )
                    [node, isok] = self.zoom( L, node );     % L.f < node.f
                    return;
                end
                if self.isStrongWolfe( node )
                    isok = 1;
                    return;
                end
                % 
                % Coming to here, node must satisfy Arimijo conditions. If
                % node.Df >= 0 together with the known conditions, L.Df <0,
                % it can deduce that there has an acceptable step in the
                % interval, [ L, node ].
                if node.Df >= 0
                    [node, isok] = self.zoom( node, L );     % node.f < L.f
                    return;
                end
                % 
                % Coming to here, we get node.f satisfy Armijo condition
                % and node.Df < 0 , which means that L can be substituted 
                % by node because L also satisfy Arimijo conditions and 
                % L.Df < 0 but node.alpha > L.alpha 
                L = node;
                alpha_guess = node.alpha + 2^iter;
                iter = iter + 1;
            end
            isok = 0;
            fprintf( '\nLinesearchWolfe::search, find no length step, alpha_max may too small!\n' );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function node = expandAlpha( self, N, sltMode )
            % make alpha largger when it satisfies Goldstein conditions
            % sltMode: 1 is wolfe conditions expand, 2 is goldstein expand.
            % 
            node = N;
            tauf = self.tau;
            N    = self.getPoint( tauf*N.alpha );
            while self.isArmijo( N ) && ( self.isStrongWolfe( N ) || (sltMode == 2) )...
                    && ( N.f < node.f )
                node = N;
                tauf = tauf*self.tau_acc;         % accelerate expand speed
                N    = self.getPoint( tauf*N.alpha );
            end
        end
    end
    
    methods
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function self = LinesearchWolfe( )
            % constructor
            %
            self@LinesearchSetting( 'LinesearchWolfe' );
            self.method = 'bisection';
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setInterpolate( self, name )
            % set interpolate method
            %
            % name: 'bisection', 'cubic', 'Quadratic', 'Quadratic2'
            %
            method_name = {'bisection', 'cubic', 'Quadratic'};
            for k = 1 : length( method_name )
                if strcmp( name, method_name{k})
                    self.method = name;
                    return;
                end
            end
            error( 'LinesearchWolfe::setInterpolate, no this interpolation, name, %s.\n',...
                name );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        function [node, isok] = run( self, alpha_guess )
            % main function 
            %
            [node, isok] = self.search( alpha_guess );
            % 
            % If node does not satisfy Curvature conditions but Goldstein
            % conditions, which isok=2, make it find largest alpha.
            if isok == 2
                node  = self.expandAlpha( node, isok );
            end
        end
    end
    
end