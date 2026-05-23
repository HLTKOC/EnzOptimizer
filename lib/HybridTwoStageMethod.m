classdef HybridTwoStageMethod < GradientSearchSetting
    % Two-stage optimizer: global coarse search followed by local refinement.
    %
    % Default configuration:
    %   stage 1: MROMethod
    %   stage 2: AdamMethod
    
    properties (SetAccess = private, Hidden = true)
        global_optimizer
        local_optimizer
        global_iterations
        local_iterations
    end
    
    methods(Access = private, Hidden = true)
        function syncCommonSettings(self)
            self.global_optimizer.setTolerance(self.tol);
            self.global_optimizer.setTolerance_grad(self.tol_grad);
            self.local_optimizer.setTolerance(self.tol);
            self.local_optimizer.setTolerance_grad(self.tol_grad);
            if self.verbose
                self.global_optimizer.verbose_on();
                self.local_optimizer.verbose_on();
            else
                self.global_optimizer.verbose_off();
                self.local_optimizer.verbose_off();
            end
            if self.save_iterate
                self.global_optimizer.save_iterate_on();
                self.local_optimizer.save_iterate_on();
            else
                self.global_optimizer.save_iterate_off();
                self.local_optimizer.save_iterate_off();
            end
        end
    end
    
    methods
        function self = HybridTwoStageMethod(f, global_optimizer, local_optimizer)
            self@GradientSearchSetting(f, LinesearchWolfe(), 'HybridTwoStageMethod');
            if nargin < 2 || isempty(global_optimizer)
                global_optimizer = MROMethod(f);
            end
            if nargin < 3 || isempty(local_optimizer)
                local_optimizer = AdamMethod(f);
            end
            self.global_optimizer = global_optimizer;
            self.local_optimizer = local_optimizer;
            self.global_iterations = 100;
            self.local_iterations = 400;
        end
        
        function setGlobalOptimizer(self, optimizer)
            self.global_optimizer = optimizer;
        end
        
        function setLocalOptimizer(self, optimizer)
            self.local_optimizer = optimizer;
        end
        
        function setStageIterations(self, global_iterations, local_iterations)
            if global_iterations < 0 || global_iterations ~= fix(global_iterations)
                error('HybridTwoStageMethod::setStageIterations, global_iterations must be a non-negative integer.');
            end
            if local_iterations < 0 || local_iterations ~= fix(local_iterations)
                error('HybridTwoStageMethod::setStageIterations, local_iterations must be a non-negative integer.');
            end
            self.global_iterations = global_iterations;
            self.local_iterations = local_iterations;
        end
        
        function setLearningRate(self, alpha)
            if ismethod(self.local_optimizer, 'setLearningRate')
                self.local_optimizer.setLearningRate(alpha);
            else
                error('HybridTwoStageMethod::setLearningRate, local optimizer does not support LearningRate.');
            end
        end
        
        function setMomentum(self, beta)
            if ismethod(self.local_optimizer, 'setMomentum')
                self.local_optimizer.setMomentum(beta);
            else
                error('HybridTwoStageMethod::setMomentum, local optimizer does not support Momentum.');
            end
        end
        
        function setBeta1Beta2(self, beta1, beta2)
            if ismethod(self.local_optimizer, 'setBeta1Beta2')
                self.local_optimizer.setBeta1Beta2(beta1, beta2);
            else
                error('HybridTwoStageMethod::setBeta1Beta2, local optimizer does not support Beta1Beta2.');
            end
        end
        
        function setEpsilon(self, epsilon)
            if ismethod(self.local_optimizer, 'setEpsilon')
                self.local_optimizer.setEpsilon(epsilon);
            else
                error('HybridTwoStageMethod::setEpsilon, local optimizer does not support Epsilon.');
            end
        end
        
        function setAlphaDecay(self, alpha_decay)
            if ismethod(self.local_optimizer, 'setAlphaDecay')
                self.local_optimizer.setAlphaDecay(alpha_decay);
            else
                error('HybridTwoStageMethod::setAlphaDecay, local optimizer does not support AlphaDecay.');
            end
        end
        
        function setGradientClip(self, clip_norm)
            if ismethod(self.local_optimizer, 'setGradientClip')
                self.local_optimizer.setGradientClip(clip_norm);
            else
                error('HybridTwoStageMethod::setGradientClip, local optimizer does not support GradientClip.');
            end
        end
        
        function setPopulationSize(self, population_size)
            if ismethod(self.global_optimizer, 'setPopulationSize')
                self.global_optimizer.setPopulationSize(population_size);
            else
                error('HybridTwoStageMethod::setPopulationSize, global optimizer does not support PopulationSize.');
            end
        end
        
        function setCoefficients(self, inertia, cognitive, social)
            if ismethod(self.global_optimizer, 'setCoefficients')
                self.global_optimizer.setCoefficients(inertia, cognitive, social);
            else
                error('HybridTwoStageMethod::setCoefficients, global optimizer does not support Coefficients.');
            end
        end
        
        function setSearchRadius(self, search_radius, min_radius)
            if ismethod(self.global_optimizer, 'setSearchRadius')
                if nargin < 3
                    self.global_optimizer.setSearchRadius(search_radius);
                else
                    self.global_optimizer.setSearchRadius(search_radius, min_radius);
                end
            else
                error('HybridTwoStageMethod::setSearchRadius, global optimizer does not support SearchRadius.');
            end
        end
        
        function setVelocityScale(self, velocity_scale)
            if ismethod(self.global_optimizer, 'setVelocityScale')
                self.global_optimizer.setVelocityScale(velocity_scale);
            else
                error('HybridTwoStageMethod::setVelocityScale, global optimizer does not support VelocityScale.');
            end
        end
        
        function setFractions(self, elite_fraction, global_fraction)
            if ismethod(self.global_optimizer, 'setFractions')
                self.global_optimizer.setFractions(elite_fraction, global_fraction);
            else
                error('HybridTwoStageMethod::setFractions, global optimizer does not support Fractions.');
            end
        end
        
        function setRestart(self, stagnation_limit, restart_fraction)
            if ismethod(self.global_optimizer, 'setRestart')
                self.global_optimizer.setRestart(stagnation_limit, restart_fraction);
            else
                error('HybridTwoStageMethod::setRestart, global optimizer does not support Restart.');
            end
        end
        
        function setBounds(self, lower_real, upper_real, lower_imag, upper_imag)
            if ismethod(self.global_optimizer, 'setBounds')
                self.global_optimizer.setBounds(lower_real, upper_real, lower_imag, upper_imag);
            else
                error('HybridTwoStageMethod::setBounds, global optimizer does not support Bounds.');
            end
        end
        
        function setFixFirst(self, state)
            if ismethod(self.global_optimizer, 'setFixFirst')
                self.global_optimizer.setFixFirst(state);
            end
            if ismethod(self.local_optimizer, 'setFixFirst')
                self.local_optimizer.setFixFirst(state);
            end
        end
        
        function setMaxIteration(self, max_iter)
            if length(max_iter) ~= 1 || rem(max_iter, 1) ~= 0
                error('HybridTwoStageMethod::setMaxIteration, expected a scalar and integer!');
            end
            if max_iter < 0 || max_iter > 1e6
                error('HybridTwoStageMethod::setMaxIteration, bad number of iterator, %d!', max_iter);
            end
            self.max_iter = max_iter;
            self.global_iterations = max(1, floor(0.2*max_iter));
            self.local_iterations = max(1, max_iter - self.global_iterations);
        end
        
        function x = minimize(self, x0)
            self.syncCommonSettings();
            self.global_optimizer.setMaxIteration(self.global_iterations);
            self.local_optimizer.setMaxIteration(self.local_iterations);
            
            if self.verbose
                fprintf(2, '\nHybridTwoStageMethod stage 1: global search\n');
            end
            x_mid = self.global_optimizer.minimize(x0);
            
            if self.verbose
                fprintf(2, '\nHybridTwoStageMethod stage 2: local refinement\n');
            end
            x = self.local_optimizer.minimize(x_mid);
            
            self.x0 = x(:);
        end
    end
end
