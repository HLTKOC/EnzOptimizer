classdef Target < handle
    %
    % Description
    % -----------
    % 
    % -----------
    %
    properties( SetAccess = private, Hidden = true )
        dim                         % dimeter of Mask
        
        crdnt                       % crdnt.size:   size of picture, scalar
                                    % crdnt.scale:  scale of pitcure, scalar
                                    % crdnt.x:      cartesian coordinate, x
                                    % crdnt.y:      cartesian coordinate, y
                                    % crdnt.theta:  polar coordinate, theta
                                    % crdnt.rho:    polar coordinate, rho
                                    % crdnt.mask:   object mask
    end
    
    methods( Access = private, Hidden = true )
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function updateCoordinate( self, siz, scale )
            % Update the coordiante paraments according to the input, size
            % and scale
            % 
            if siz <= 0 || mod( siz, 2 ) ~= 0
                error( 'Target::updateCoordinate, size must be > 0 and even.\n');
            end
            % 
            % Obtain coordinate
            self.crdnt.size   = siz;
            self.crdnt.scale = scale;
            x                 = linspace( -scale/2, scale/2, siz );
            y                 = x;
            [self.crdnt.x, self.crdnt.y]...
                              = meshgrid( x, y );
            [self.crdnt.theta, self.crdnt.rho]...
                              = cart2pol( self.crdnt.x, self.crdnt.y );
            % 
            % Obtain coordinate mask( default mask is a circle whose radius
            % is half of size )
            self.crdnt.mask  = 1*(self.crdnt.rho <= scale/2);    % salar type
            self.crdnt.mask( ~self.crdnt.mask ) = nan;
        end
    end
    
    methods
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function self = Target( size, scale, varargin )
            % Constructor
            % 
            p = inputParser;
            p.addParameter( 'dim',   scale,  @isnumeric );
            p.parse( varargin{:} );
            self.dim = p.Results.dim;
            updateCoordinate( self, size, scale );
        end
        %%%%%%%%%%%%%%%%%%%%%%%  Arguments parts %%%%%%%%%%%%%%%%%%%%%%%%%%
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setSize( self, siz )
            % Set size of picture
            % 
            self.updateCoordinate( siz, self.crdnt.scale );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setScale( self, scale )
            % Set length of picture
            % 
            self.updateCoordinate( self.crdnt.size, scale );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function setMask( self, dim )
            % Set length of mask
            % 
            self.dim = dim;
            self.crdnt.mask  = 1*(self.crdnt.rho <= dim/2);    % salar type
            self.crdnt.mask( ~self.crdnt.mask ) = nan;
        end
        %%%%%%%%%%%%%%%%%%%%%%%  Tool parts %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function gate = opticalGate( self, ratio, gateNum, varargin )
            % Obtain optical gate.
            % ratio:   slit width / optical constant
            % gateNum: gate number in the picture, double type
            % 
            p = inputParser;
            p.addParameter( 'isMask', true,  @islogical );
            p.parse( varargin{:} );
            if gateNum < 1
                error( 'Target::opticalGate, gate number should be larger than 0.\n' );
            end
            % 
            d = ceil( self.crdnt.size/gateNum );
            a = ceil( d*ratio );
            num = floor( gateNum );
            if (d*num + a) < self.crdnt.size
                num = num + 1;
            end
            %
            % Generate optical gate
            gate = zeros( self.crdnt.size );
            for k = 1 : num
                if (a + d*(k - 1)) < self.crdnt.size
                    gate( :, (1 + d*(k - 1)):(a + d*(k - 1)) ) = 1;
                else
                    gate( :, (1 + d*(k - 1)):self.crdnt.size ) = 1;
                end
            end
            %
            % detemine whether puts mask into optical gate or not
            if p.Results.isMask
                gate = gate.*self.crdnt.mask;
            end
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function pic = putInMask( self, rawPic )
            % Put one picture into mask
            % 
            pic = rawPic.*self.crdnt.mask;
        end
    end
    
end