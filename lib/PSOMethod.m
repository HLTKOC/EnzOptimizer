classdef PSOMethod < GradientSearchSetting
    % Particle swarm optimizer for complex ENZ/Zernike coefficients.
    %
    % This global optimizer only needs funND.eval(x). Gradients are used
    % only for optional logging and stopping when available.
    
    properties (SetAccess = private, Hidden = true)
        population_size
        inertia
        cognitive
        social
        search_radius
        velocity_scale
        fix_first
        lower_real
        upper_real
        lower_imag
        upper_imag
        best_x
        best_f
    end
    
    methods(Access = private, Hidden = true)
        function b = expandBound(~, value, n)
            if isempty(value)
                b = [];
            elseif isscalar(value)
                b = repmat(value, n, 1);
            else
                b = value(:);
                if length(b) ~= n
                    error('PSOMethod: bound length must match x0 length.');
                end
            end
        end
        
        function state = hasBounds(self)
            state = ~isempty(self.lower_real) && ~isempty(self.upper_real) ...
                    && ~isempty(self.lower_imag) && ~isempty(self.upper_imag);
        end
        
        function X = clipPosition(self, X)
            if ~self.hasBounds()
                return;
            end
            n = size(X, 1);
            lb_r = repmat(self.expandBound(self.lower_real, n), 1, size(X, 2));
            ub_r = repmat(self.expandBound(self.upper_real, n), 1, size(X, 2));
            lb_i = repmat(self.expandBound(self.lower_imag, n), 1, size(X, 2));
            ub_i = repmat(self.expandBound(self.upper_imag, n), 1, size(X, 2));
            X = min(max(real(X), lb_r), ub_r) + 1i*min(max(imag(X), lb_i), ub_i);
        end
        
        function X = randomPosition(self, x0, count)
            n = length(x0);
            if self.hasBounds()
                lb_r = repmat(self.expandBound(self.lower_real, n), 1, count);
                ub_r = repmat(self.expandBound(self.upper_real, n), 1, count);
                lb_i = repmat(self.expandBound(self.lower_imag, n), 1, count);
                ub_i = repmat(self.expandBound(self.upper_imag, n), 1, count);
                X = lb_r + rand(n, count).*(ub_r - lb_r) ...
                    + 1i*(lb_i + rand(n, count).*(ub_i - lb_i));
            else
                X = repmat(x0, 1, count) ...
                    + self.search_radius*(randn(n, count) + 1i*randn(n, count));
            end
            if self.fix_first
                X(1, :) = x0(1);
            end
            X = self.clipPosition(X);
        end
        
        function fvals = evaluatePopulation(self, X)
            fvals = ones(1, size(X, 2))*inf;
            for idx = 1:size(X, 2)
                f = self.funND.eval(X(:, idx));
                if isfinite(f)
                    fvals(idx) = real(f);
                end
            end
        end
        
        function gmax = gradientMaxAt(self, x)
            try
                g = self.funND.grad(x);
                gmax = max(abs([real(g(:)); imag(g(:))]));
            catch
                gmax = nan;
            end
        end
    end
    
    methods
        function self = PSOMethod(f)
            self@GradientSearchSetting(f, LinesearchWolfe(), 'PSOMethod');
            self.population_size = 40;
            self.inertia         = 0.72;
            self.cognitive       = 1.49;
            self.social          = 1.49;
            self.search_radius   = 0.3;
            self.velocity_scale  = 0.1;
            self.fix_first       = true;
            self.lower_real      = [];
            self.upper_real      = [];
            self.lower_imag      = [];
            self.upper_imag      = [];
            self.best_x          = [];
            self.best_f          = inf;
        end
        
        function setPopulationSize(self, population_size)
            if ~isscalar(population_size) || population_size < 2 || population_size ~= fix(population_size)
                error('PSOMethod::setPopulationSize, population_size must be an integer >= 2.');
            end
            self.population_size = population_size;
        end
        
        function setCoefficients(self, inertia, cognitive, social)
            if inertia < 0 || cognitive < 0 || social < 0
                error('PSOMethod::setCoefficients, coefficients must be non-negative.');
            end
            self.inertia = inertia;
            self.cognitive = cognitive;
            self.social = social;
        end
        
        function setSearchRadius(self, search_radius)
            if ~isscalar(search_radius) || search_radius <= 0
                error('PSOMethod::setSearchRadius, search_radius must be positive.');
            end
            self.search_radius = search_radius;
        end
        
        function setVelocityScale(self, velocity_scale)
            if ~isscalar(velocity_scale) || velocity_scale < 0
                error('PSOMethod::setVelocityScale, velocity_scale must be non-negative.');
            end
            self.velocity_scale = velocity_scale;
        end
        
        function setBounds(self, lower_real, upper_real, lower_imag, upper_imag)
            self.lower_real = lower_real;
            self.upper_real = upper_real;
            self.lower_imag = lower_imag;
            self.upper_imag = upper_imag;
        end
        
        function clearBounds(self)
            self.lower_real = [];
            self.upper_real = [];
            self.lower_imag = [];
            self.upper_imag = [];
        end
        
        function setFixFirst(self, state)
            self.fix_first = logical(state);
        end
        
        function x = minimize(self, x0)
            self.f_history    = ones(1, self.max_iter)*nan;
            self.gmax_history = ones(1, self.max_iter)*nan;
            self.xmse_history = ones(1, self.max_iter)*nan;
            
            self.x0 = x0(:);
            n = length(self.x0);
            X = self.randomPosition(self.x0, self.population_size);
            X(:, 1) = self.x0;
            V = self.velocity_scale*self.search_radius*(randn(n, self.population_size) ...
                + 1i*randn(n, self.population_size));
            if self.fix_first
                V(1, :) = 0;
            end
            
            fvals = self.evaluatePopulation(X);
            pbest = X;
            pbest_f = fvals;
            [self.best_f, best_idx] = min(pbest_f);
            self.best_x = pbest(:, best_idx);
            
            for k = 1:self.max_iter
                gmax = self.gradientMaxAt(self.best_x);
                if self.verbose
                    fprintf('%3d-> Residual = %8.4g, |gradient| = %8.4g\n', k, self.best_f, gmax);
                end
                
                if self.best_f <= self.tol || (~isnan(gmax) && gmax <= self.tol_grad)
                    break;
                end
                
                if self.save_iterate
                    self.f_history(k) = self.best_f;
                    self.gmax_history(k) = gmax;
                    self.xmse_history(k) = self.funND.xMse(self.best_x);
                end
                
                r1 = rand(n, self.population_size);
                r2 = rand(n, self.population_size);
                G = repmat(self.best_x, 1, self.population_size);
                V = self.inertia*V + self.cognitive*r1.*(pbest - X) ...
                    + self.social*r2.*(G - X);
                if self.fix_first
                    V(1, :) = 0;
                end
                X = self.clipPosition(X + V);
                if self.fix_first
                    X(1, :) = self.x0(1);
                end
                
                fvals = self.evaluatePopulation(X);
                improved = fvals < pbest_f;
                pbest(:, improved) = X(:, improved);
                pbest_f(improved) = fvals(improved);
                [iter_best_f, best_idx] = min(pbest_f);
                if iter_best_f < self.best_f
                    self.best_f = iter_best_f;
                    self.best_x = pbest(:, best_idx);
                end
            end
            
            if k == self.max_iter
                fprintf(2, '\nCome to max iteration number, fail!\n');
            else
                fprintf(2, '\nSuccess!\n');
            end
            self.x0 = self.best_x;
            x = self.x0;
        end
    end
end
