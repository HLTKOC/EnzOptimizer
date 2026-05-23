classdef QuasiNewtonMethod < GradientSearchSetting
    %
    % Description
    % -----------
    % 
    % -----------
    %
    properties (SetAccess = private, Hidden = true)                           
        mode                                      % 'BFGS', 'DFP', 'SR1'...
    end
    
    methods(Access = private, Hidden = true)
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function H = BFGS( self, g0, g1, s, H )
            % Attain Hessian matrix by BFGS method
            % 
            y  = g1 - g0;
            sy = self.mydot( s, y );
            z  = H*y;
            H  = H + self.mydot( y, s + z )/sy^2*(s*s') - (z*s' + s*z')/sy;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function H = DFP( self, g0, g1, s, H )
            % Attain Hessian matrix by DFP method
            % 
            y  = g1 - g0;
            sy = self.mydot( s, y );
            z  = H*y;
            H  = H + (s/sy)*s' - ( z/self.mydot( y, z ) )*z';
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function H = hessEval( self, g0, g1, s, H )
            % get Hessian matrix by class argument, mode
            % 
            switch self.mode
                case 'BFGS'
                    H = self.BFGS( g0, g1, s, H );
                case 'DFP'
                    H = self.DFP( g0, g1, s, H );
                otherwise
                    error( 'QuasiNewtonMethod::hessEval, mode=%s no exist!\n',...
                        self.mode );
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function H0 = getInitHessian( self, y, s, mode )
            % get origin Hessian matrix, H0
            % 
            n = length( y );
            switch mode
                case 1
                    beta = 1;
                case 2
                    beta = self.mydot( y, s )/self.mydot( y, y );
                    if beta <= 0
                        beta = 1;
                    end
                otherwise
                    error( 'QuasiNewtonMethod::getInitHessian, no this mode!\n' );
            end
            H0 = beta*eye( n );
        end
    end
    
    methods
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function self = QuasiNewtonMethod( f, ls )
            % Constructor
            % 
            self@GradientSearchSetting( f, ls, 'QuasiNewtonMethod' );
            self.mode          = 'BFGS';
            self.linesearch.setC1C2( 1e-4, 0.9 );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setMode( self, mode )
            % set quasi-Newton mode, BFGS and DFP at present
            % 
            list = { 'BFGS', 'DFP' };
            for k = 1 : length( list )
                if strcmp( list{k}, mode )
                    self.mode = mode;
                    return;
                end
            end
            error( 'QuasiNewtonMethod::setMode, mode=%s no exist', mode )
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function x = minimize( self, x0 )
            % Main function in quasi-Newton method with the purpose of getting
            % local or global minimum value
            % 
            % Initial stored space
            self.f_history       = ones( 1, self.max_iter )*nan;
            self.gmax_history    = ones( 1, self.max_iter )*nan;
            self.xmse_history    = ones( 1, self.max_iter )*nan;
            % 
            self.x0    = x0(:);
            [ f0, g0 ] = self.funND.eval_FG( self.x0 );
            % 
            for k = 1 : self.max_iter
                % Debug message
                if self.verbose
                    fprintf( '%3d-> Residual = %8.4g, |gradient| = %8.4g    ', ...
                            k, f0, max( abs( [real( g0 ); imag( g0 )] ) ) );
                end
                %
                % Satisfy toleration condition, break the circulation
                if f0 <= self.tol ||...
                        ( max( abs( [real( g0 ); imag( g0 )] )) <= self.tol_grad )
                    break;
                end
                %
                % Save consequency, f(x)
                if self.save_iterate
                    self.f_history(k) = f0;
                    self.gmax_history(k) = max( abs( [real( g0 ); imag( g0 )] ) );
                    self.xmse_history(k) = self.funND.xMse( self.x0 );
                end
                % 
                % Get minimize direction, d
                if k == 1
                    % First time using the direction of gradient descent
                    self.d = -g0;
                else
                    % Update direction by Quasi-newton method
                    self.d = -H*g0;
                end
                %
                % Get minimize step, alpha
                fun1D  = self.getFun1D( self.funND );
                self.linesearch.setFunction( fun1D );
                % Run line search algorithm. output node contains alpha,
                % f(alpha), Df(alpha)
                [node, isok] = self.linesearch.run( 1 );
                % 
                % isok = 0: line search fail. 
                %        1: satisfy Strong Wolfe conditions
                %        2: satisfy Goldstein conditions
                if ~isok
                    break;
                end
                % 
                % Debug message
                if self.verbose
                    fprintf( 'alpha = %8.4g\n', node.alpha );
                end
                % 
                % Update
                s       = node.alpha*self.d;
                self.x0 = self.x0 + s;
                g1      = self.funND.grad( self.x0 );
                if k == 1
                    % Firstly, initial Hessian maxtrix
                    y = g1 - g0;
                    H  = self.getInitHessian( y, s, 2 );           % mode 2
                else
                    % Update Hessian matrix by Quasi-newton methods
                    H  = self.hessEval( g0, g1, s, H );
                end
                %
                % stagnate
                if (f0 - node.f)*10^4 < f0
                    isok = 1;
                    break;
                end
                f0      = node.f;
                g0      = g1;
            end
            % If isok = 0, algorithm fail, isok = 1, iteration stagnate
            if ~isok 
                fprintf( 2, '\nAlgorithm fail!\n' );
            elseif k == self.max_iter
                fprintf( 2, '\nCome to max iteration number, fail!\n' );
            elseif isok == 1
                fprintf( 2, '\nStagnate, fail!\n' );
            else
                fprintf( 2, '\nSuccess!\n' );
            end
            x = self.x0;
        end
    end
    
end