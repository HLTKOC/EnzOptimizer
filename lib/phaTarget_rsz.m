function pha = phaTarget_rsz( img, sz, r, rdio )
    % resize the image size 
    % 'image' is the input phase target
    % 'sz' is the output size
    % 'r' is the radius of lens
    % 'rdio' is the radio getting from img by radius
    %
    if 2 ~= length( sz )
        error( 'phaTarget_rsz:: sz should be 2 dimension vector.\n' );
    end
    if mod( sz(1), 2 ) || mod( sz(2), 2 )
        error( 'phaTarget_rsz:: the element of siz should be even.\n' );
    end
    if r > sz(1) || r > sz(2)
        error( 'phaTarget_rsz:: r should be smaller than every elements of sz.\n' );
    end
    pha = zeros( sz );
    img = imresize( img, 2*r*rdio/max( size( img ) ) );
    sz_ud = size( img );
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % about smile.jpeg
    smi = abs( img - 256 );
    img = 1*( smi > 200 );
    img = imdilate( img, strel( 'square', 3 ) ) ;
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    pha( (sz(1)/2-sz_ud(1)/2+1):(sz(1)/2+sz_ud(1)/2), ...
        (sz(2)/2-sz_ud(2)/2+1):(sz(2)/2+sz_ud(2)/2) ) =  img; 
end