classdef ScalarDiffraction < handle
    %
    % Description
    % -----------
    % 
    % -----------
    %
    properties( SetAccess = private, Hidden = true )
        lambda                  % wave length, unit/micron
        aperture                % the scale of aperture, unit/micron
        focus                   % focal length, unit/micron
        
        pix                     % pix.size: pix number in picture, even integer
                                % pix.scale: length of ccd picture, unit/micron
    end
    
    
    methods
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function self = ScalarDiffraction( varargin )
            % Constructor
            % 
            p = inputParser;
            p.addParameter( 'lambda',   0.532,  @isnumeric );
            p.addParameter( 'aperture', 8000,  @isnumeric );
            p.addParameter( 'focus',    9000,  @isnumeric );
            p.addParameter( 'pixSize',  100,  @isnumeric );
            p.addParameter( 'pixScale', 6.5, @isnumeric );
            p.parse( varargin{:} );
            self.lambda      = p.Results.lambda;
            self.aperture    = p.Results.aperture;
            self.focus       = p.Results.focus;
            self.pix.size    = p.Results.pixSize;
            self.pix.scale   = p.Results.pixScale;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function [siz, scale, dim] = pupilCoordinate( self )
            % coordinate in pupil plane or frequent domain
            % getting from imaging plane
            % 
            siz   = self.pix.size;
            scale = self.lambda*self.focus/self.pix.scale;
            dim   = self.aperture;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function pupil = pupilFunc( ~, phase, varargin )
            % get pupil function or ctf
            % 
            p = inputParser;
            p.addRequired(  'phase',                           @isnumeric );
            p.addParameter( 'amplitude', ones( size( phase) ), @isnumeric );
            p.parse( phase, varargin{:} );
            phase = p.Results.phase;
            amp   = p.Results.amplitude;
            pupil = amp.*exp( 1i*phase );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function ctf   = getCtf( self, phase, varargin )
            % get ctf from phase and amplitude in the pupil
            % 
            p = inputParser;
            p.addRequired(  'phase',                           @isnumeric );
            p.addParameter( 'amplitude', ones( size( phase) ), @isnumeric );
            p.parse( phase, varargin{:} );
            ctf = self.pupilFunc( p.Results.phase, 'amplitude', p.Results.amplitude );
            ctf( isnan( ctf ) ) = 0;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function otf   = getOtf( self, phase, varargin )
            % get otf from phase and amplitude in the pupil
            % 
            p = inputParser;
            p.addRequired(  'phase',                           @isnumeric );
            p.addParameter( 'amplitude', ones( size( phase) ), @isnumeric );
            p.parse( phase, varargin{:} );
            psf = self.getPsf( p.Results.phase, 'amplitude', p.Results.amplitude );
            otf  = abs( fftshift( fft2(ifftshift( psf ) ) ) );
            otf  = otf./max( max( otf(:) ) );
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        function psf   = getPsf( self, phase, varargin )
            % get psf of monochromatic light
            % 
            p = inputParser;
            p.addRequired(  'phase',                           @isnumeric );
            p.addParameter( 'amplitude', ones( size( phase) ), @isnumeric );
            p.parse( phase, varargin{:} );
            pupil = self.pupilFunc( p.Results.phase, 'amplitude', p.Results.amplitude );
            pupil( isnan( pupil ) ) = 0;
            psf = abs( fftshift( fft2( pupil ) ) ).^2;
        end
        %- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        
    end
    
end