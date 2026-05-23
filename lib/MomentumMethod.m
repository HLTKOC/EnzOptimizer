classdef MomentumMethod < GradientSearchSetting
    % Gradient descent with momentum for complex ENZ/Zernike coefficients.
    %
    % The objective object must provide:
    %   eval_FG(x), grad(x), and optionally xMse(x).
    
    properties (SetAccess = private, Hidden = true)
        alpha
        beta
        alpha_decay
        clip_norm
        fix_first
        best_x
        best_f
    end
    
    methods(Access = private, Hidden = true)
        function g = clipGradient(self, g)
            if self.clip_norm <= 0
                return;
            end
            g_norm = sqrt(sum(abs(g(:)).^2));
            if g_norm > self.clip_norm
                g = g*self.clip_norm/g_norm;
            end
        end
        
        function gmax = gradientMax(~, g)
            gmax = max(abs([real(g(:)); imag(g(:))]));
        end
    end
    
    methods
        function self = MomentumMethod(f)
            self@GradientSearchSetting(f, LinesearchWolfe(), 'MomentumMethod');
            self.alpha       = 1e-3;
            self.beta        = 0.9;
            self.alpha_decay = 0;
            self.clip_norm   = 0;
            self.fix_first   = true;
            self.best_x      = [];
            self.best_f      = inf;
        end
        
        function setLearningRate(self, alpha)
            if ~isscalar(alpha) || alpha <= 0
                error('MomentumMethod::setLearningRate, alpha must be a positive scalar.');
            end
            self.alpha = alpha;
        end
        
        function setMomentum(self, beta)
            if ~isscalar(beta) || beta < 0 || beta >= 1
                error('MomentumMethod::setMomentum, beta must be in [0, 1).');
            end
            self.beta = beta;
        end
        
        function setAlphaDecay(self, alpha_decay)
            if ~isscalar(alpha_decay) || alpha_decay < 0
                error('MomentumMethod::setAlphaDecay, alpha_decay must be non-negative.');
            end
            self.alpha_decay = alpha_decay;
        end
        
        function setGradientClip(self, clip_norm)
            if ~isscalar(clip_norm) || clip_norm < 0
                error('MomentumMethod::setGradientClip, clip_norm must be non-negative.');
            end
            self.clip_norm = clip_norm;
        end
        
        function setFixFirst(self, state)
            self.fix_first = logical(state);
        end
        
        function x = minimize(self, x0)
            self.f_history    = ones(1, self.max_iter)*nan;
            self.gmax_history = ones(1, self.max_iter)*nan;
            self.xmse_history = ones(1, self.max_iter)*nan;
            
            self.x0 = x0(:);
            if self.fix_first
                x_first = self.x0(1);
            else
                x_first = [];
            end
            
            velocity = zeros(size(self.x0));
            [f0, g0] = self.funND.eval_FG(self.x0);
            self.best_x = self.x0;
            self.best_f = f0;
            
            for k = 1:self.max_iter
                gmax = self.gradientMax(g0);
                if self.verbose
                    fprintf('%3d-> Residual = %8.4g, |gradient| = %8.4g    ', k, f0, gmax);
                end
                
                if f0 <= self.tol || gmax <= self.tol_grad
                    break;
                end
                
                if self.save_iterate
                    self.f_history(k) = f0;
                    self.gmax_history(k) = gmax;
                    self.xmse_history(k) = self.funND.xMse(self.x0);
                end
                
                g0 = self.clipGradient(g0);
                alpha_k = self.alpha/(1 + self.alpha_decay*(k - 1));
                velocity = self.beta*velocity + g0;
                x1 = self.x0 - alpha_k*velocity;
                if self.fix_first
                    x1(1) = x_first;
                end
                
                [f1, g1] = self.funND.eval_FG(x1);
                if ~isfinite(f1)
                    velocity = zeros(size(velocity));
                    g1 = g0;
                    f1 = f0;
                    x1 = self.x0;
                end
                
                if f1 < self.best_f
                    self.best_f = f1;
                    self.best_x = x1;
                end
                
                if self.verbose
                    fprintf('alpha = %8.4g\n', alpha_k);
                end
                
                self.x0 = x1;
                f0 = f1;
                g0 = g1;
            end
            
            if self.best_f < f0
                self.x0 = self.best_x;
            end
            
            if k == self.max_iter
                fprintf(2, '\nCome to max iteration number, fail!\n');
            else
                fprintf(2, '\nSuccess!\n');
            end
            x = self.x0;
        end
    end
end
