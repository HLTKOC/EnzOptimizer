function pha = phaTarget_bar( sz, r )
    % create a phase target -- gradient bar
    % 'sz' is a 2-D vector; 'r' is the radius of lens
    %
    if 2 ~= length( sz )
        error( 'phaTarget_bar:: sz should be 2 dimension vector.\n' );
    end
    if mod( sz(1), 2 ) || mod( sz(2), 2 )
        error( 'phaTarget_bar:: the element of siz should be even.\n' );
    end
    if r > sz(1) || r > sz(2)
        error( 'phaTarget_bar:: r should be smaller than every elements of sz.\n' );
    end
    xv = linspace( -sz(1)/2, sz(1)/2, sz(1) );
    yv = linspace( sz(2)/2, -sz(2)/2, sz(2) );
    [xm, ym] = meshgrid( xv, yv );
    rho      = sqrt( xm.^2 + ym.^2 );
    mask = (rho <= r);
    %
    nbar = 4;
    cptr = [ sz(1)/2, sz(2)/2 ];
    lbor = r;
    hbor = ceil( r/5 );
    slt  = ceil( r/4 );
    luptr = [cptr(1) - ceil( slt/2 ) - nbar/2*hbor - (nbar/2-1)*slt + 1,...
        cptr(2) - ceil( lbor/2 ) + 1];
    %
    cl = luptr(2);
    var = [3, 2, 1, 0.5];
    pha = zeros( sz );
    for k = 1 : nbar
        rw = luptr(1) + (hbor + slt)*(k - 1);
        pha( rw:(rw+hbor-1), cl:(cl+lbor-1) ) = var(k);
    end
    pha = pha.*mask;
end