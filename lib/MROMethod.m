classdef MROMethod < GradientSearchSetting
    % MRO-style global optimizer for complex ENZ/Zernike coefficients.
    %
    % The implementation uses elite reproduction, local spores around good
    % candidates, global spores for exploration, and a decaying search radius.
    
    properties (SetAccess = private, Hidden = true)
        population_size
        elite_fraction
        global_fraction
        search_radius
        min_radius
        restart_fraction
        stagnation_limit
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
                    error('MROMethod: bound length must match x0 length.');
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
        
        function radius = currentRadius(self, k)
            if self.max_iter <= 1
                radius = self.min_radius;
            else
                ratio = 1 - (k - 1)/(self.max_iter - 1);
                radius = self.min_radius + (self.search_radius - self.min_radius)*ratio;
            end
        end
    end
    
    methods
        function self = MROMethod(f)
            self@GradientSearchSetting(f, LinesearchWolfe(), 'MROMethod');
            self.population_size  = 40;
            self.elite_fraction   = 0.2;
            self.global_fraction  = 0.25;
            self.search_radius    = 0.3;
            self.min_radius       = 1e-4;
            self.restart_fraction = 0.25;
            self.stagnation_limit = 25;
            self.fix_first        = true;
            self.lower_real       = [];
            self.upper_real       = [];
            self.lower_imag       = [];
            self.upper_imag       = [];
            self.best_x           = [];
            self.best_f           = inf;
        end
        
        function setPopulationSize(self, population_size)
            if ~isscalar(population_size) || population_size < 2 || population_size ~= fix(population_size)
                error('MROMethod::setPopulationSize, population_size must be an integer >= 2.');
            end
            self.population_size = population_size;
        end
        
        function setFractions(self, elite_fraction, global_fraction)
            if elite_fraction <= 0 || elite_fraction > 1 || global_fraction < 0 || global_fraction > 1
                error('MROMethod::setFractions, fractions must satisfy 0 < elite <= 1 and 0 <= global <= 1.');
            end
            self.elite_fraction = elite_fraction;
            self.global_fraction = global_fraction;
        end
        
        function setSearchRadius(self, search_radius, min_radius)
            if ~isscalar(search_radius) || search_radius <= 0
                error('MROMethod::setSearchRadius, search_radius must be positive.');
            end
            if nargin < 3
                min_radius = self.min_radius;
            end
            if ~isscalar(min_radius) || min_radius < 0 || min_radius > search_radius
                error('MROMethod::setSearchRadius, min_radius must be in [0, search_radius].');
            end
            self.search_radius = search_radius;
            self.min_radius = min_radius;
        end
        
        function setRestart(self, stagnation_limit, restart_fraction)
            if ~isscalar(stagnation_limit) || stagnation_limit < 1 || stagnation_limit ~= fix(stagnation_limit)
                error('MROMethod::setRestart, stagnation_limit must be a positive integer.');
            end
            if ~isscalar(restart_fraction) || restart_fraction < 0 || restart_fraction > 1
                error('MROMethod::setRestart, restart_fraction must be in [0, 1].');
            end
            self.stagnation_limit = stagnation_limit;
            self.restart_fraction = restart_fraction;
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
            fvals = self.evaluatePopulation(X);
            [self.best_f, best_idx] = min(fvals);
            self.best_x = X(:, best_idx);
            stall = 0;
            
            for k = 1:self.max_iter
                [fvals, order] = sort(fvals);
                X = X(:, order);
                if fvals(1) < self.best_f
                    self.best_f = fvals(1);
                    self.best_x = X(:, 1);
                    stall = 0;
                else
                    stall = stall + 1;
                end
                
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
                
                elite_count = max(1, ceil(self.elite_fraction*self.population_size));
                elites = X(:, 1:elite_count);
                radius = self.currentRadius(k);
                new_X = zeros(n, self.population_size);
                new_X(:, 1) = self.best_x;
                
                for idx = 2:self.population_size
                    if rand < self.global_fraction
                        candidate = self.randomPosition(self.x0, 1);
                    else
                        parent = elites(:, randi(elite_count));
                        candidate = parent + radius*(0.25 + rand) ...
                            *(randn(n, 1) + 1i*randn(n, 1));
                    end
                    if self.fix_first
                        candidate(1) = self.x0(1);
                    end
                    new_X(:, idx) = self.clipPosition(candidate);
                end
                
                if stall >= self.stagnation_limit && self.restart_fraction > 0
                    restart_count = floor(self.restart_fraction*self.population_size);
                    if restart_count > 0
                        restart_idx = (self.population_size - restart_count + 1):self.population_size;
                        new_X(:, restart_idx) = self.randomPosition(self.x0, length(restart_idx));
                    end
                    stall = 0;
                end
                
                X = new_X;
                fvals = self.evaluatePopulation(X);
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
