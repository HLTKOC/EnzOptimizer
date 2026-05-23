function mySubplot( varargin )
    % redefine subplot
    % 
    % basic arguments
        top = 0.03;
        btm = 0.03;
        lft = 0.03;
        rgt = 0.15;
        gap = 0.03; % interval between images
    if length( varargin ) == 2
        % colorbar
        occp = varargin{1}; % colorbar occupy scope, 2D vector
        rows = varargin{2};
        fig_h = ( 1- top - btm - (rows - 1) * gap) / rows;
        axes( 'position', [1 - rgt - 0.1, btm + gap/2 + (rows - occp(2))*(fig_h + gap),...
                           0.2,          (occp(2) - occp(1))*(fig_h + gap) - 2*gap ] );
        axis off;
        colorbar();
%         caxis( [0, 1] )
    end
    if length( varargin ) == 3
        % subplot
        rows = varargin{1};
        cols = varargin{2};
        idx  = varargin{3};
        if rem( rows, 1 ) ~= 0 && rem( cols, 1 ) ~= 0 && rem( idx, 1 )
            error( 'rows, cols and idx should be integer.\n' );
        end
        if idx > rows*cols
            error( 'idx over range.\n' );
        end
        % figure setting
        fig_h = ( 1- top - btm - (rows - 1) * gap) / rows;
        fig_w = ( 1- lft - rgt - (cols - 1) * gap) / cols;
        % 
        tb  = zeros( rows, cols );
        cnt = 0;
        for n = 1 : rows
            for m = 1 : cols
                cnt = cnt + 1;
                tb( n, m ) = cnt;
            end
        end
        [ rw, cl ] = find( tb == idx );
        pos   = [ lft + (cl - 1)*(fig_w + gap),...
                  1 - (top + rw*fig_h + (rw - 1)*gap),...
                  fig_w,...
                  fig_h,...
                ];
        axes( 'position', pos );
    end
end