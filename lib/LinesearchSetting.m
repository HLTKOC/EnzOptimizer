classdef LinesearchSetting < handle
    %
    % Description
    % -----------
    % 
    % -----------
    %
    properties(SetAccess = protected, Hidden = true)
        object          % object using the class, LinesearchSetting
        
        fun1D           % Object used in the linesearch that contains the methods
                        % f(alpha)   = fun1D.eval(alpha)
                        % f'(alpha)  = fun1D.eval_D(alpha)
                        % f''(alpha) = fun1D.eval_D_DD(alpha)  (may no need)
        
        c1              % Armijo constant to accept the step (0, 1/2]:
                        % f(alpha) <= f(0) + c1*alpha*f'(0) 
                        %
        c2              % Wolfe constant to accept the step [c1, 1/2]:
                        % f'(alpha) = c2*f'(0)
                        
        alpha_min       % minimum accepted step
        alpha_max       % maximum accepted step
        
        tau             % multiplicative factor
        tau_acc         % modify tau to accelerate exploration for large or very small interval
          
        Point0          % a structure body, including
                        % Point0.alpha: 0
                        % Point0.f:     f(0)
                        % Point0.Df:    f'(0)
        
        c1Df0           % stored value max(c1*f'(0), slopemax)
        c2Df0           % stored value c2*f'(0)
        c2AbsDf0        % stored value c2*abs(f'(0))
    end
    
    methods(Access = protected, Hidden = true)
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function point = getPoint( self, alpha )
            % get f(x) and f'(x), output node is a structural body
            % containing alpha, f(alpha), f'(alpha)
            %
            point.alpha = alpha;
            point.f     = self.fun1D.eval( alpha );
            point.Df    = self.fun1D.eval_D( alpha );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function initPoint0( self )
            % This function set some value of initial point, x0, which
            % contains f0, Df0, c1Df0, c2AbsDf0
            % 
            self.Point0      = self.getPoint( 0 );
            self.c1Df0       = self.c1*self.Point0.Df;
            self.c2Df0       = self.c2*self.Point0.Df;
            self.c2AbsDf0    = abs( self.c2Df0 );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function state = isArmijo( self, node )
            % judge node satisfy Armijo condition or not
            %
            % input: node contain: alpha, f, Df
            % output: state is bool
            % 
            state = ( node.f <= self.Point0.f + self.c1Df0*node.alpha );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function state = isCurvature( self, node )
            % Judge node satisfy curvature condition
            % 
            % input, node containing alpha, f(alpha), f'(alpha)
            % output, state is bool
            % 
            state = ( abs( node.Df ) <= -self.c2Df0 );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function state = isStrongWolfe( self, node )
            % judge node satify strong curvature condition or not. Strong
            % curvature condition is the second condition in strong Wolfe
            % conditions.
            %
            % input: node contain: alpha, f, Df
            % output: state is bool
            % 
            state = ( abs( node.Df ) <= self.c2AbsDf0 );
        end
    end
    
    methods
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function self = LinesearchSetting( object )
            % constructor
            %
            self.object      = object;
            self.c1          = 1e-4;
            self.c2          = 0.9;
            self.alpha_min   = 1e-10;
            self.alpha_max   = 1e3;
            self.tau         = 1.1;
            self.tau_acc     = 1.2;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setFunction( self, fun1D )
            % set the function object used in the 1D minimization
            %
            self.fun1D = fun1D;
            initPoint0( self );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setAlphaRange( self, amin, amax )
            % set the range of alpha step
            %
            p = inputParser;
            p.addRequired( 'amin',  @isscalar );
            p.addRequired( 'amax',  @isscalar );
            p.parse( amin, amax );
            amin = p.Results.amin;
            amax = p.Results.amax;
            if amin >= amax || amin > 1e-50 || amax < 1e50
                error( '%s::setAlphaRange, bad range [%g, %g].\n',...
                    self.object, amin, amax );
            end
            self.alpha_min = amin;
            self.alpha_max = amax;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setC1C2( self, c1, c2 )
            % set the coefficients c1 (Armijo) and c2 (Wolfe) for
            % linesearch
            %
            seps = sqrt( eps );
            % set c1: (0, 0.5]
            if c1 > 0.5
                fprintf( '%s::setC1C2, constant c1 = %g must be <= 0.5, set to 0.5.\n',...
                     self.object, c1 );
                self.c1 = 0.5;
            elseif c1 < seps
                fprintf( '%s::setC1C2, constant c1 = %g must be >= %g, set to %g.\n',...
                    self.object, c1, seps, seps );
                self.c1 = seps;
            else
                self.c1 = c1;
            end
            % set c2: [c1, 0.5]
            if c2 < self.c1
                fprintf( '%s::setC1C2, constant c2 = %g must be >= c1 = %g.\n',...
                    self.object, c2, self.c1 );
                self.c2 = self.c1;
            elseif c2 < 0.5
                fprintf( '%s::setC1C2, constant c2 = %g must be >= 0.5, set to 0.5.\n',...
                    self.object, c2 );
                self.c2 = 0.5;
            else
                self.c2 = c2;
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        function setTau( self, tau )
            % set tau used in outwardGrow
            if ( tau < 1 ) || ( tau > 1000 )
                error( '%s::setTau, constant tau must be >1 and <1000, tau = %g.\n',...
                    self.object, tau);
            end
            self.tau = tau;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        function setTau_acc( self, tau_acc )
            % set acceleration factor used in outward and inward search
            %
            if ( tau_acc < 1 ) || ( tau_acc > 10 )
                error( '%s::setTau_acc, constant tau_acc must be >1 and <10, tau_acc = %g.\n',...
                    self.object, tau_acc);
            end
            self.tau_acc = tau_acc;
        end
    end
end