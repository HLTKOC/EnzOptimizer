classdef (Abstract) FunctionTemplateND < handle
    %
    % Description
    % -----------
    % This class implement two methods (apart from the constructor), which
    % evaluate the first derivative (the second derivative is not necessary
    % here) of a N-D function. It also provides the finite difference ways
    % to compute gradient and Hessian matrix, which user can obatin meeting 
    % their needing. 
    % -----------
    % 
    properties (SetAccess = protected, Hidden = true)
        N                                           % arity of the function
    end
    
    methods(Abstract)
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        f           = eval( self, x )         % function value, f(x)
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        g           = grad( self, x )         % function gradient, f'(x)
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
%         H           = hessian( self, x )      % function Hessian matrix
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        [ f, g ]    = eval_FG( self, x )      % function value and gradient
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
%         [ f, g, h ] = eval_FGH( self, x )     % function value, gradient and Hessian
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        mse         = mse_x( self, x )        % the mean square error of x
    end
    
    % Finite difference approximation
    methods(Access = protected, Hidden = true)
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function g = FD_grad( self, x )
            % Finite difference approximation of the gradient of function
            % 
            h  = max( 1, abs( x ) )*eps^(1/3);
            xp = x;
            xm = x;
            g  = zeros( 1, length( x ) );
            for k = 1 : length( x )
                xp(k) = x(k) + h(k);
                xm(k) = x(k) - h(k);
                fp    = self.eval( xp );
                fm    = self.eval( xm );
                g(k)  = (fp - fm)./(2*h(k));
                xp(k) = x(k);
                xm(k) = x(k);
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function H = FD_hessian( self, x )
            % Finite difference approximation of the Hessian matrix of function
            % Baseed on a code by Brendan C. Wood
            % Copyright (c) 2011, Brendan C. Wood <b.wood@unb.ca>
            % 
            len = length( x );
            H = zeros( len );
            h = max( 1,abs( x ) )*eps^(1/3); %0.1*ones(3,1); % ricetta di cucina, attenzione x e' un vettore
            % 
            % For each dimension of objective function
            for k = 1 : len
                % Derivative at first point (left)
                x1    = x;
                x1(k) = x(k) - h(k);
                df1   = self.grad( x1 );
                % 
                % Derivative at second point (right)
                x2    = x;
                x2(k) = x(k) + h(k);
                df2   = self.grad( x2 );
                % 
                % Differentiate between the two derivatives
                d2f = (df2 - df1)./(2*h(k));
                % 
                % assign as column i of Hessian
                H(:, k) = d2f;
            end
            % 
            % Make H symmetric numerically, this is not mandatory but could help
            H = 0.5*(H + H.');
        end
    end
end