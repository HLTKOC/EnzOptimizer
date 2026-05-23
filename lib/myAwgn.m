function ImgNos = myAwgn( Img, snr )
    % adding additive white gaussian noise to Img
    % snr: signal noise ratio, such as 45dB
    % 
    img_var = var( Img(:) );
    nos_var = img_var/10^(snr/10);
    [ rows, cols, num ] = size( Img );
    ImgNos = zeros( rows, cols, num );
    for k = 1 : num
        y = randn( rows, cols );
        ImgNos(:, :, k) = Img(:, :, k) + (y - mean( y(:) ))/std( y(:) )*sqrt( nos_var );
    end
end