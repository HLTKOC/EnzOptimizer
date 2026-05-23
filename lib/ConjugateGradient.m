classdef ConjugateGradient < GradientSearchSetting
    %
    % Description
    % -----------
    % 
    % -----------
    %
    properties (SetAccess = private, Hidden = true)                           
        mode                          % 'HS', 'FR', 'DY'...
        angle_too_small               %  restart flag
    end
    
    methods(Access = private, Hidden = true)
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = HS( ~, g1, g0, d0, ~ )
            % M.R.Hestenes and E.L.Stiefel
            % Methods of conjugate gradients for solving linear systems,
            % J. Research Nat. Bur. Standards, 49 (1952), pp. 409‚Ä?36
            y    = g1 - g0;
            beta = dot(g1,y)/dot(d0,y);
            d    = -g1 + beta * d0;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = HSplus( ~, g1, g0, d0, ~ )
            % M. J. D. Powell
            % Nonconvex minimization calculations and the conjugate gradient method,
            % Numerical Analysis (Dundee, 1983), Lecture Notes in Mathematics, Vol. 1066,
            % Springer-Verlag, Berlin, 1984, pp. 122‚Ä?41.
            y    = g1 - g0;
            beta = max(0,dot(g1,y)/dot(d0,y));
            d    = -g1 + beta * d0;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = FR( ~, g1, g0, d0, ~ )
            % R. Fletcher and C. Reeves
            % Function minimization by conjugate gradients,
            % Comput. J., 7 (1964), pp. 149‚Ä?54.
            beta = dot(g1,g1)/dot(g0,g0);
            d    = -g1 + beta * d0;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = PRP( ~, g1, g0, d0, ~ )
            % E. Polak and G. Ribiere
            % Note sur la convergence de directions conjugees,
            % Rev. Francaise Informat Recherche Opertionelle, 3e Annee 16 (1969), pp. 35‚Ä?3.
            %
            % B. T. Polyak,
            % The conjugate gradient method in extreme problems,
            % USSR Comp. Math. Math. Phys., 9 (1969), pp. 94‚Ä?12.
            y    = g1 - g0;
            beta = dot(g1,y)/dot(g0,g0);
            d    = -g1 + beta * d0;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = PRPplus( ~, g1, g0, d0, ~ )
            % J. C. Gilbert and J. Nocedal
            % Global convergence properties of conjugate gradient methods for optimization,
            % SIAM J. Optim., 2 (1992), pp. 21‚Ä?2.
            y    = g1 - g0;
            beta = max(0,dot(g1,y)/dot(g0,g0));
            d    = -g1 + beta * d0;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = aPRP( ~, g1, g0, ~, s )
            % N. Andrei
            % Another nonlinear conjugate gradient algorithm with sufficient descent conditions for unconstrained optimization
            % ICI Technical Reports, November 22, 2006
            y    = g1-g0;
            beta = ( dot(y,g1) - dot(y,y)*dot(s,g1)/dot(g0,g0) )/dot(y,s); % ORIGINAL
            d    = -g1 + beta * s;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = CCOMB( ~, g1, g0, ~, s )
            % N. Andrei
            % New hybrid conjugate gradient algorithms as a convex combination of PRP and DY for unconstrained optimization
            % ICI Technical Report, October 1, 2007.
            % CHANGED s <- d0
            % check restart criteria of Powell
            y     = g1 - g0;
            ys    = dot(y,s);
            yg1   = dot(y,g1);
            g00   = dot(g0,g0);
            g11   = dot(g1,g1);
            prp   = yg1/g00;
            dy    = g11/ys;
            theta = max( 0, min( 1, yg1*(ys-g00)/(yg1*ys-g00*g11) ) );
            beta  = (1-theta)*prp + theta * dy;
            d     = -g1 + beta * s;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = NDOMB( ~, g1, g0, ~, s )
            % N. Andrei
            % New hybrid conjugate gradient algorithms for unconstrained optimization
            % Encyclopedia of Optimization, 2nd Edition, C.A. Floudas, and P. Pardalos (Eds.), August 2008, Entry 761.
            y     = g1 - g0;
            ys    = dot(y,s);
            yg1   = dot(y,g1);
            g00   = dot(g0,g0);
            g11 = dot(g1,g1);
            prp   = yg1/g00;
            dy    = g11/ys;
            theta = max( 0, min( 1, (yg1*ys - g00*(yg1-dot(s,g1)))/(yg1*ys-g00*g11) ) );
            beta  = (1-theta)*prp + theta * dy;
            d     = -g1 + beta * s;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = CD( ~, g1, g0, d0, ~ )
            % R. Fletcher
            % Practical Methods of Optimization vol. 1: Unconstrained Optimization,
            % John Wiley & Sons, New York, 1987.
            beta = -dot(g1,g1)/dot(g0,d0);
            d    = -g1 + beta * d0;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = LS( ~, g1, g0, d0, ~ )
            % Y. Liu and C. Storey
            % Efficient generalized conjugate gradient algorithms, Part 1: Theory,
            % J. Optim. Theory Appl., 69 (1991), pp. 129‚Ä?37.
            y    = g1 - g0;
            beta = -dot(g1,y)/dot(g0,d0);
            d    = -g1 + beta * d0;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = DY( ~, g1, g0, d0, ~ )
            % Y. H. Dai and Y. Yuan
            % A nonlinear conjugate gradient method with a strong global convergence property
            % SIAM J. Optim., 10 (1999), pp. 177‚Ä?82.
            y    = g1 - g0;
            beta = dot(g1,g1)/dot(y,d0);
            d    = -g1 + beta * d0;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = DL( ~, g1, g0, ~, s )
            % Y.H. Dai and L.Z. Liao
            % New conjugacy conditions and related nonlinear conjugate gradient methods
            % Appl. Math. Optim., 43 (2001), pp. 87-101
            y    = g1 - g0;
            t    = 0.1;
            beta = dot(g1,y-t*s)/dot(y,s);
            d    = -g1 + beta * s;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = DLplus( ~, g1, g0, ~, s )
            % H. Yabe and M. Takano
            % Global convergence properties of nonlinear conjugate gradient methods with modified secant conditions
            % Computational Optimization and Applications, 28 (2004), pp.203-225.
            y    = g1 - g0;
            t    = 0.1;
            ys   = dot(y,s);
            beta = max(0,dot(g1,y)/ys) - t*dot(g1,s)/ys;
            d    = -g1 + beta * s;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = ACGA( ~, g1, g0, ~, s )
            % N. Andrei
            % Another nonlinear conjugate gradient algorithm for unconstrained optimization
            % ICI Technical Report, May 16, 2007.
            y    = g1 - g0;
            ys   = dot(y,s);
            beta = (dot(y,g1)/ys) * ( 1 - dot(s,g1)/ys ); % changed s <= d0
            d    = -g1 + beta * s;
            % check if necessary to reset direction
            if dot(d,g1) > -1e-3 * norm(d) * norm(g1)
            d = -g1;
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = ACGAplus( ~, g1, g0, ~, s )
            % N. Andrei
            % Another nonlinear conjugate gradient algorithm for unconstrained optimization
            % ICI Technical Report, May 16, 2007.
            y    = g1 - g0;
            ys   = dot(y,s);
            beta = max(0,dot(y,g1)/ys) * ( 1 - dot(s,g1)/ys );
            d    = -g1 + beta * s;
            % check if necessary to reset direction
            if dot(d,g1) > -1e-3 * norm(d) * norm(g1)
            d = -g1;
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = CGSD( ~, g1, g0, ~, s )
            % N. Andrei, A Dai-Yuan
            % conjugate gradient algorithm with sufficient descent and conjugacy conditions for unconstrained optimization.
            % Applied Mathematics Letters, vol.21, 2008, pp.165-171.
            y     = g1-g0;
            ys    = dot(y,s);
            yg1   = dot(y,g1);
            g11   = dot(g1,g1);
            theta = g11/yg1;
            beta  = (g11-yg1*dot(s,g1)/ys)/ys;
            d     = -theta * g1 + beta * s;
            % check if necessary to reset direction
            if dot(d,g1) > -1e-3 * norm(d) * sqrt(g11)
            d = -g1;
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = BM( ~, g1, g0, ~, s )
            % E. Birgin and J.M. MartiÃÅnez
            % A spectral conjugate gradient method for unconstrained optimization
            % Applied Mathematics and Optimization, 43, pp.117-128, 2001.
            y     = g1-g0;
            ys    = dot(y,s);
            theta = dot(s,s)/ys;
            beta  = dot(theta*y-s,g1)/ys;
            d     = -theta * g1 + beta * s;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = BMplus( ~, g1, g0, ~, s )
            % E. Birgin and J.M. MartiÃÅnez
            % A spectral conjugate gradient method for unconstrained optimization
            % Applied Mathematics and Optimization, 43, pp.117-128, 2001.
            y     = g1-g0;
            ys    = dot(y,s);
            theta = dot(s,s)/ys;
            beta  = (max(0,dot(theta*y,g1))-dot(s,g1))/ys;
            d     = -theta * g1 + beta * s;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = N( ~, g1, g0, d0, s )
            % W. W. Hager and H. Zhang
            % A new conjugate gradient method with guaranteed descent and an efficient line search
            % SIAM J. Optim., 16(1), 170‚Ä?92. 2003
            y    = g1 - g0;
            z    = y - (2*dot(y,y)/dot(d0,y))*d0;
            eta  = -1/(norm(s)*min(0.01,norm(g0)));
            beta = max( eta, dot(z,g1)/dot(s,y) );
            d    = -g1 + beta * s;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = HyTAS( ~, g1, g0, d0, ~ )
            % D. Touati-Ahmed and C. Storey
            % Efficient hybrid conjugate gradient techniques,
            % J. Optim. Theory Appl., 64 (1990), pp. 379‚Ä?97.
            g0g0    = dot(g0,g0);
            betaPRP = dot(g1,g1-g0)/g0g0;
            betaFR  = dot(g1,g1)/g0g0;
            if 0 <= betaPRP && betaPRP <= betaFR
            beta = betaPRP;
            else
            beta = betaFR;
            end
            d = -g1 + beta * d0;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = HyHS( ~, g1, g0, d0, ~ )
            % Y. F. Hu and C. Storey
            % Global convergence result for conjugate gradient methods,
            % J. Optim. Theory Appl., 71 (1991), pp. 399‚Ä?05.
            g0g0    = dot(g0,g0);
            betaPRP = dot(g1,g1-g0)/g0g0;
            betaFR  = dot(g1,g1)/g0g0;
            beta    = max(0,min(betaPRP,betaFR));
            d       = -g1 + beta * d0;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = HyNG( ~, g1, g0, d0, ~ )
            % J. C. Gilbert and J. Nocedal
            % Global convergence properties of conjugate gradient methods for optimization,
            % SIAM J. Optim., 2 (1992), pp. 21‚Ä?2.
            g0g0    = dot(g0,g0);
            betaPRP = dot(g1,g1-g0)/g0g0;
            betaFR  = dot(g1,g1)/g0g0;
            beta    = max(-betaFR,min(betaPRP,betaFR));
            d       = -g1 + beta * d0;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = HyDY( ~, g1, g0, d0, ~ )
          % Y. H. Dai and Y. Yuan
          % An efficient hybrid conjugate gradient method for unconstrained optimization,
          % Ann. Oper. Res., 103 (2001), pp. 33‚Ä?7.
          beta = dot(g1,g1)/max( dot(d0,g1-g0), -dot(g0,d0));
          d    = -g1 + beta * d0;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function d = dirEval( self, g1, g0, d0, s )
            % Compute the value of `beta` for the selected nonlinear CG method
            switch ( self.mode )
                case 'GRAD';  d = -g1; % standard gradient method
                case 'ACGA';  d = self.ACGA( g1, g0, d0, s );
                case 'ACGA+'; d = self.ACGAplus( g1, g0, d0, s );
                case 'BM';    d = self.BM( g1, g0, d0, s );
                case 'BM+';   d = self.BMplus( g1, g0, d0, s );
                case 'CCOMB'; d = self.CCOMB( g1, g0, d0, s );
                case 'CD';    d = self.CD( g1, g0, d0, s );
                case 'CGSD';  d = self.CGSD( g1, g0, d0, s );
                case 'DL';    d = self.DL( g1, g0, d0, s );
                case 'DL+';   d = self.DLplus( g1, g0, d0, s );
                case 'DY';    d = self.DY( g1, g0, d0, s );
                case 'FR';    d = self.FR( g1, g0, d0, s );
                case 'HS';    d = self.HS( g1, g0, d0, s );
                case 'HS+';   d = self.HSplus( g1, g0, d0, s );
                case 'HyDY';  d = self.HyDY( g1, g0, d0, s );
                case 'HyHS';  d = self.HyHS( g1, g0, d0, s );
                case 'HyNG';  d = self.HyNG( g1, g0, d0, s );
                case 'HyTAS'; d = self.HyTAS( g1, g0, d0, s );
                case 'LS';    d = self.LS( g1, g0, d0, s );
                case 'N';     d = self.N( g1, g0, d0, s );
                case 'NDOMB'; d = self.NDOMB( g1, g0, d0, s );
                case 'aPRP';  d = self.aPRP( g1, g0, d0, s );
                case 'PRP';   d = self.PRP( g1, g0, d0, s );
                case 'PRP+';  d = self.PRPplus( g1, g0, d0, s );
                otherwise
                    error('ConjugateGradient::dirEval, no method selected.');
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    end
    
    methods
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function self = ConjugateGradient( f, ls )
            % constructor
            %
            self@GradientSearchSetting( f, ls, 'ConjugateGradient' );
            self.mode            = 'PRP';
            self.angle_too_small = cos( pi/2 + pi/180 );      % 90-1 degree
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setMode( self, mode )
            % set method mode
            % 
            list = { ...
                    'GRAD', ...
                    'ACGA','ACGA+', ...
                    'BM', 'BM+', ...
                    'CCOMB', 'CD', 'CGSD', ...
                    'DL', 'DL+', 'DY', ...
                    'FR', ...
                    'HS','HS+', ...
                    'HyDY', 'HyHS', 'HyNG', 'HyTAS', ...
                    'LS', ...
                    'N', 'NDOMB', ...
                    'aPRP', 'PRP','PRP+' ...
                };
            for k = 1 : length( list )
                if strcmp( mode, list{k} )
                    self.mode = mode;
                    return;
                end
            end
            error( 'ConjugateGradient::setMode, no this mode, %s!\n', mode );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function x = minimize( self, x0 )
            % Main function in ConjugateGradient with the purpose of getting
            % local or global minimum value
            % 
            % Initial stored space
            self.f_history       = ones( 1, self.max_iter )*nan;
            self.gmax_history    = ones( 1, self.max_iter )*nan;
            % 
            self.x0    = x0(:);
            [ f0, g0 ] = self.funND.eval_FG( self.x0 );
            f1         = f0;
            g1         = g0;
            for k = 1 : self.max_iter
                % Debug message
                if self.verbose
                    fprintf( '%3d-> Residual = %8.4g, |gradient| = %8.4g    ', ...
                            k, f1, max( abs( [real( g1); imag( g1 )] ) ) );
                end
                %
                % Satisfy toleration condition, break the circulation
                if f1 <= self.tol || max( abs( [real( g1); imag( g1 )] )) <= self.tol_grad
                    break;
                end
                %
                % Save consequency, f(x)
                if self.save_iterate
                    self.f_history(k) = f1;
                    self.gmax_history(k) = max( abs( [real( g1 ); imag( g1 )] ) );
                end
                %
                % Get minimize direction, d
                if k == 1
                    self.d = -g1;                               % first iteration, search direction is -gradient
                elseif abs( self.mydot( g0, g1 ) ) >= 0.2*self.mydot( g1, g1 )
                    % check restart criteria of Powell
                    if self.verbose
                        fprintf( 2, '[Powell restart]    ' );
                    end
                    self.d = -g1;                               % restart direction
                else
                    self.d = self.dirEval( g1, g0, self.d, s ); % determine minimize direction
                    %
                    % Cleck whether the direction is descending.
                    % if direction is >= 89 degree from gradient reset to
                    % gradient directions. use >= to catch d == 0
                    if self.mydot( self.d, -g1 ) <= norm( self.d )*norm( g1 )*self.angle_too_small
                        if self.verbose
                            fprintf( 2, '[angle ~90, reset]    ' );
                        end
                        self.d = -g1;                           % restart direction
                    end
                end
                %
                % Get minimize step, alpha
                fun1D = self.getFun1D( self.funND );
                self.linesearch.setFunction( fun1D );
                [node, isok] = self.linesearch.run( 1 );        % node contain alpha, f(alpha), f'(alpha)
                % 
                % isok = 0: line search fail. 
                %        1: satisfy Strong Wolfe conditions
                %        2: satisfy Goldstein conditions
                if ~isok
                    break;          % algorithm fail
                end
                % 
                % Debug message
                if self.verbose
                    fprintf( 'alpha = %8.4g\n', node.alpha );
                end
                %
                % Update gradient and step
                g0      = g1;
                s       = node.alpha*self.d;
                self.x0 = self.x0 + s;
                %
                % Update f1(x) and g1(x)
                f1      = node.f;
                g1      = self.funND.grad( self.x0 );
            end
            % If isok = 0, algorithm fail
            if ~isok 
                fprintf( 2, '\nAlgorithm fail!\n' );
            elseif k == self.max_iter
                fprintf( 2, '\nCome to max iteration number, fail!\n' );
            else 
                fprintf( 2, '\nSuccess!\n' );
            end
            x = self.x0;
        end
    end
    
end