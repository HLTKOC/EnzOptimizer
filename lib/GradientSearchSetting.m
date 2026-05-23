classdef GradientSearchSetting < handle
    %
    % Description
    % -----------
    % 
    % -----------
    %
    properties (SetAccess = protected, Hidden = true)
        object                        % object using the class, GradientSearchSetting
        
        funND                         % Object used in the Conjuate gradient contain
                                      % f(x)      = funND.eval(x)
                                      % f'(x)     = funND.eval_D(x)
                                      % f''(x)    = funND.eval_DD(x) (may no need)
                                      
        fun1D                         % Object used in the line search contain getting from funND
                                      % L(alpha)  = fun1D.eval(alpha)
                                      % L'(alpha) = fun1D.eval_D(alpha)
                                      % L''(alpha)= fun1D.eval_DD(alpha) (may no need)
                                      
        linesearch                    % line search method, using in obtaining 
                                      % step, alpha
                                      
        x0                            % guess point
        d                             % search direction ( n array, [n, 1] )
        
        tol                           % tollerance per f(x)
        tol_grad                      % tollerance per |grad|
        
        max_iter                      % maximal iteration
        
        verbose                       % if true do some additional printing 
        save_iterate                  % if true save iteration
        
        f_history                     % store f(x) in each iteration
        gmax_history                  % store maxium of gradient in each iteration
        xmse_history                  % store the mse of x in each iteration
    end
    
    methods(Access = protected, Hidden = true)
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function fun1D = getFun1D( self, funND )
            % get 1D function about alpha from funND
            % 
            fun1D.eval = @(x) funND.eval( self.x0 + x*self.d );
            %
            % normal mode
%             fun1D.eval_D = @(x) self.mydot( funND.grad( self.x0 + x*self.d ), self.d );
            %
            % fast compute mode
            fun1D.eval_D = @(x) self.funND.fun1D_EvalD( self.x0 + x*self.d, self.d ); 
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function res = mydot( ~, x, y )
            % overload dot, make it useful to complex data
            % 
            if isreal( x ) && isreal( y )
                res = dot( x, y );
            else
                res = real( dot( x, y ) );
            end
        end
    end
    
    methods
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function self = GradientSearchSetting( f, ls, object )
            % Constructor
            %
            self.object          = object;
            self.funND           = f;
            self.linesearch      = ls;
            self.tol             = 1e-6;
            self.tol_grad        = 1e-6;
            self.max_iter        = 200;
            self.verbose         = true;
            self.save_iterate    = true;
            self.f_history       = ones( 1, self.max_iter )*nan;
            self.gmax_history    = ones( 1, self.max_iter )*nan;
            self.xmse_history    = ones( 1, self.max_iter )*nan;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setFunction( self, f )
            % reset function 
            % 
            self.funND = f;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setLineSearch( self, ls )
            % reset initial point, x0
            % 
            self.x0 = ls;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setTolerance( self, tol )
            % set tolerance, f(x)
            % 
            if tol <= 0
                error( '%s::setTolerance, bad tolerance to f, %g!\n', ...
                    self.object, tol );
            end
            self.tol = tol;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setTolerance_grad( self, tol )
            % set tolerance gradient
            % 
            if tol <= 0
                error( '%s::setTolerance_f, bad tolerance to f, %g!\n', ...
                    self.object, tol );
            end
            self.tol_grad = tol;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setMaxIteration( self, max_iter )
            % set maximial iteration
            % 
            if length( max_iter ) ~= 1 || rem( max_iter, 1 ) ~= 0
                error( '%s::setMaxIteration, expected a scalar and integer!\n', self.object );
            end
            if max_iter < 0 || max_iter > 1e6
                error( '%s::setMaxIteration, bad number of iterator, %d!\n', self.object, max_iter );
            end
            self.max_iter = max_iter;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function verbose_on( self )
            % open verbose and make it available to store and print
            % 
            self.verbose = true;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function verbose_off( self )
            % close verbose
            % 
            self.verbose = false;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function save_iterate_on( self )
            % Open iteration saving button
            % 
            self.save_iterate = true;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function save_iterate_off( self )
            % Close iteration saving button
            % 
            self.save_iterate = false;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function mse = get_xmse_history( self )
            % output xmse_history
            mse = self.xmse_history;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function drawErrGraphic( self, varargin )
            % draw decent graphic of error function
            % 
            % Copy data
            p = inputParser;
            p.addParameter( 'type', 'f', @ischar );
            p.addParameter( 'figure', 0, @isnumeric );
            p.parse( varargin{:} );
            %
            if p.Results.figure
                figure( p.Results.figure )
            else
                figure
            end
            %
            switch p.Results.type
                case 'f'
                    f_vector                      = self.f_history;
                    f_vector( isnan( f_vector ) ) = [];
                    plot( f_vector );
%                     title( 'Error function value in the proceducre of iteration' );
                    xlabel( 'iterations')
                    ylabel( 'psf error');
                case 'grad'
                    gmax_vector                         = self.gmax_history;
                    gmax_vector( isnan( gmax_vector ) ) = [];
                    plot( gmax_vector );
%                     title( 'max gradient in the proceducre of iteration' );
                    xlabel( 'iterations')
                    ylabel( 'the gradient value of Error function ');
                case 'both'
                    f_vector                      = self.f_history;
                    f_vector( isnan( f_vector ) ) = [];
                    subplot(1, 2, 1)
                    plot( f_vector );
%                     title( 'Error function value in the proceducre of iteration' );
                    xlabel( 'iterations')
                    ylabel( 'psf error');
                    %
                    gmax_vector                         = self.gmax_history;
                    gmax_vector( isnan( gmax_vector ) ) = [];
                    subplot(1, 2, 1)
                    plot( gmax_vector );
%                     title( 'max gradient in the proceducre of iteration' );
                    xlabel( 'iterations')
                    ylabel( 'the gradient value of Error function ');
                otherwise
                    error( 'no this selection.\n' );
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function drawXmseGraphic( self, varargin )
            % draw mse of x at each iteration
            % 
            p = inputParser;
            p.addParameter( 'figure', 0, @(x) (x>=0) && isnumeric(x) );
            p.parse( varargin{:} );
            x_vector  = self.xmse_history;
            % Delete nan data
            x_vector( isnan( x_vector ) ) = [];
            if p.Results.figure
                figure( p.Results.figure )
            else
                figure
            end
            hold on
            plot( x_vector );
            xlabel( 'iterations')
            ylabel( 'mse of coefficients');
            hold off;
        end
    end
end