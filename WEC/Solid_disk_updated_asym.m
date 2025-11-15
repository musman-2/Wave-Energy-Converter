close all
clear all
clc
format long

eta = 1e2;

pp = 3;

oo = 3;

n = 10;

infty = 1e4;

m = 5; 

RTol = 1e-12;

BB = zeros(m,1);
BB(1) = 1;

AA = zeros(m,m);
AA_alt_1 = zeros(m,m);
AA_alt_2_1 = zeros(m,m);
AA_alt_2_sin = zeros(m,m);
AA_alt_2_cos = zeros(m,m);
AA_alt = zeros(m,m);

% 1 - sqrt( ( 1 + sqrt( 1 + ( eta ./ k ).^4 ) ) ./ ( 2 * ( 1 + ( eta ./ k ) .^4 ) ) )
% sqrt( ( sqrt( 1 + ( eta ./ k ).^4 ) - 1 ) ./ ( 2 * ( 1 + ( eta ./ k ) .^4 ) ) )

aa_fun = @(i,j,k) k .* ( 1 - k ./ sqrt( k.^2 + 1i * eta^2 ) ) .* besselj( 2 * i + 1 / 2 , k ) .* besselj( 2 * j + 1 / 2 , k );
aa_fun_r = @(i,j,k) k .* ( 1 - sqrt( ( 1 + sqrt( 1 + ( eta ./ k ).^4 ) ) ./ ( 2 * ( 1 + ( eta ./ k ) .^4 ) ) ) ) .* besselj( 2 * i + 1 / 2 , k ) .* besselj( 2 * j + 1 / 2 , k );
aa_fun_i = @(i,j,k) k .* sqrt( ( sqrt( 1 + ( eta ./ k ).^4 ) - 1 ) ./ ( 2 * ( 1 + ( eta ./ k ) .^4 ) ) ) .* besselj( 2 * i + 1 / 2 , k ) .* besselj( 2 * j + 1 / 2 , k );

aa_fun_alt_1 = @(i,j,k) ( 1 / pi ) .* ( 1 - k ./ sqrt( k.^2 + 1i * eta^2 ) ) .* ( R1( 2 * i , k ) .* R1( 2 * j , k ) + R2( 2 * i - 1 , k ) .* R2( 2 * j - 1 , k ) );
aa_fun_alt_1_r = @(i,j,k) ( 1 / pi ) .* ( 1 - sqrt( ( 1 + sqrt( 1 + ( eta ./ k ).^4 ) ) ./ ( 2 * ( 1 + ( eta ./ k ) .^4 ) ) ) ) .* ( R1( 2 * i , k ) .* R1( 2 * j , k ) + R2( 2 * i - 1 , k ) .* R2( 2 * j - 1 , k ) );
aa_fun_alt_1_i = @(i,j,k) ( 1 / pi ) .* sqrt( ( sqrt( 1 + ( eta ./ k ).^4 ) - 1 ) ./ ( 2 * ( 1 + ( eta ./ k ) .^4 ) ) ) .* ( R1( 2 * i , k ) .* R1( 2 * j , k ) + R2( 2 * i - 1 , k ) .* R2( 2 * j - 1 , k ) );

aa_fun_alt_sin = @(i,j,k) - ( 1 / pi ) .* ( 1 - k ./ sqrt( k.^2 + 1i * eta^2 ) ) .* ( R1( 2 * i , k ) .* R2( 2 * j - 1 , k ) + R1( 2 * j , k ) .* R2( 2 * i - 1 , k ) ) .* sin( 2 * k );
aa_fun_alt_sin_r = @(i,j,k) - ( 1 / pi ) .* ( 1 - sqrt( ( 1 + sqrt( 1 + ( eta ./ k ).^4 ) ) ./ ( 2 * ( 1 + ( eta ./ k ) .^4 ) ) ) ) .* ( R1( 2 * i , k ) .* R2( 2 * j - 1 , k ) + R1( 2 * j , k ) .* R2( 2 * i - 1 , k ) ) .* sin( 2 * k );
aa_fun_alt_sin_i = @(i,j,k) - ( 1 / pi ) .* sqrt( ( sqrt( 1 + ( eta ./ k ).^4 ) - 1 ) ./ ( 2 * ( 1 + ( eta ./ k ) .^4 ) ) ) .* ( R1( 2 * i , k ) .* R2( 2 * j - 1 , k ) + R1( 2 * j , k ) .* R2( 2 * i - 1 , k ) ) .* sin( 2 * k );

aa_fun_alt_cos = @(i,j,k) - ( 1 / pi ) .* ( 1 - k ./ sqrt( k.^2 + 1i * eta^2 ) ) .* ( R1( 2 * i , k ) .* R1( 2 * j , k ) - R2( 2 * i - 1 , k ) .* R2( 2 * j - 1 , k ) ) .* cos( 2 * k );
aa_fun_alt_cos_r = @(i,j,k) - ( 1 / pi ) .* ( 1 - sqrt( ( 1 + sqrt( 1 + ( eta ./ k ).^4 ) ) ./ ( 2 * ( 1 + ( eta ./ k ) .^4 ) ) ) ) .* ( R1( 2 * i , k ) .* R1( 2 * j , k ) - R2( 2 * i - 1 , k ) .* R2( 2 * j - 1 , k ) ) .* cos( 2 * k );
aa_fun_alt_cos_i = @(i,j,k) - ( 1 / pi ) .* sqrt( ( sqrt( 1 + ( eta ./ k ).^4 ) - 1 ) ./ ( 2 * ( 1 + ( eta ./ k ) .^4 ) ) ) .* ( R1( 2 * i , k ) .* R1( 2 * j , k ) - R2( 2 * i - 1 , k ) .* R2( 2 * j - 1 , k ) ) .* cos( 2 * k );

% aa_fun_1_l = @(i,j,k) k .* besselj( 2 * i + 1 / 2 , k ) .* besselj( 2 * j + 1 / 2 , k );
% 
% aa_fun_1_r = @(j,k) k.^2 .* ( besselj( 1 / 2 , k ) + besselj( 5 / 2 , k ) ) .* besselj( 2 * j + 1 / 2 , k );

% for ii = 0 : m - 1    
%     AA(ii+1,:) = arrayfun( @(i,j) integral( @(k) aa_fun_1_l(i,j,k) , 0 , infty , 'RelTol' , RTol ) , ii * ones(1,m) , 0 : m - 1 );
% 
%     BB(ii+1) = integral( @(k) aa_fun_1_r(ii,k) , 0 , infty , 'RelTol' , RTol );
% end


for ii = 0 : m - 1    
    AA( ii + 1 , : ) = arrayfun( @(i,j) integral( @(k) aa_fun_r(i,j,k) , 0 , pi * max( oo * 10^pp * max( i + 1 , j + 1 ) , 10^pp * floor(eta) ) , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 ) ...
                + 1i * arrayfun( @(i,j) integral( @(k) aa_fun_i(i,j,k) , 0 , pi * max( oo * 10^pp * max( i + 1 , j + 1 ) , 10^pp * floor(eta) ) , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 );
    % AA( ii + 1 , : ) = arrayfun( @(i,j) integral( @(k) aa_fun(i,j,k) , 0 , pi * max( oo * 10^pp * max( i + 1 , j + 1 ) , 10^pp * floor(eta) ) , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 );
    % AA( ii + 1 , : ) = arrayfun( @(i,j) integral( @(k) aa_fun(i,j,k) , 0 , infty , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 );

    % AA_alt_1( ii + 1 , : ) = arrayfun( @(i,j) integral( @(k) aa_fun_r(i,j,k) , 0 , oo * pi * max( i + 1 , j + 1 ) , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 ) ...
                      % + 1i * arrayfun( @(i,j) integral( @(k) aa_fun_i(i,j,k) , 0 , oo * pi * max( i + 1 , j + 1 ) , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 );
    AA_alt_1( ii + 1 , : ) = arrayfun( @(i,j) integral( @(k) aa_fun(i,j,k) , 0 , oo * pi * max( i + 1 , j + 1 ) , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 );

    % AA_alt_2_1( ii + 1 , : ) = arrayfun( @(i,j) integral( @(k) aa_fun_alt_1_r(i,j,k) , oo * pi * max( i + 1 , j + 1 ) , inf , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 ) ...
                        % + 1i * arrayfun( @(i,j) integral( @(k) aa_fun_alt_1_i(i,j,k) , oo * pi * max( i + 1 , j + 1 ) , inf , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 );
    % AA_alt_2_1( ii + 1 , : ) = arrayfun( @(i,j) integral( @(k) aa_fun_alt_1(i,j,k) , oo * pi * max( i + 1 , j + 1 ) , inf , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 );
    AA_alt_2_1( ii + 1 , : ) = arrayfun( @(i,j) integral( @(k) aa_fun_alt_1(i,j,k) , oo * pi * max( i + 1 , j + 1 ) , pi * max( oo * 10^pp * max( i + 1 , j + 1 ) , 10^pp * floor(eta) ) , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 );
    % AA_alt_2_1( ii + 1 , : ) = arrayfun( @(i,j) integral( @(k) aa_fun_alt_1_r(i,j,k) , oo * pi * max( i + 1 , j + 1 ) , pi * max( oo * 10^pp * max( i + 1 , j + 1 ) , 10^pp * floor(eta) ) , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 ) ...
                       % + 1i * arrayfun( @(i,j) integral( @(k) aa_fun_alt_1_i(i,j,k) , oo * pi * max( i + 1 , j + 1 ) , pi * max( oo * 10^pp * max( i + 1 , j + 1 ) , 10^pp * floor(eta) ) , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 );
   
    AA_alt_2_sin( ii + 1 , : ) = arrayfun( @(i,j) int_sin( i , j , eta , pp , RTol , n , oo ) , ii * ones( 1 , m ) , 0 : m - 1 );
    % AA_alt_2_sin( ii + 1 , : ) = arrayfun( @(i,j) integral( @(k) aa_fun_alt_sin(i,j,k) , oo * pi * max( i + 1 , j + 1 ) , pi * max( oo * 10^pp * max( i + 1 , j + 1 ) , 10^pp * floor(eta) ) , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 );
    % AA_alt_2_sin( ii + 1 , : ) = arrayfun( @(i,j) integral( @(k) aa_fun_alt_sin(i,j,k) , oo * pi * max( i + 1 , j + 1 ) , infty , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 );

    AA_alt_2_cos( ii + 1 , : ) = arrayfun( @(i,j) int_cos( i , j , eta , pp , RTol , n , oo ) , ii * ones( 1 , m ) , 0 : m - 1 );
    % AA_alt_2_cos( ii + 1 , : ) = arrayfun( @(i,j) integral( @(k) aa_fun_alt_cos(i,j,k) , oo * pi * max( i + 1 , j + 1 ) , pi * max( oo * 10^pp * max( i + 1 , j + 1 ) , 10^pp * floor(eta) ) , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 );
    % AA_alt_2_cos( ii + 1 , : ) = arrayfun( @(i,j) integral( @(k) aa_fun_alt_cos(i,j,k) , oo * pi * max( i + 1 , j + 1 ) , infty , 'RelTol' , RTol ) , ii * ones( 1 , m ) , 0 : m - 1 );
end


% for ii = 0 : m - 1
%     for jj = ii : m - 1
%         AA( ii + 1 , jj + 1 ) = integral( @(k) aa_fun( ii , jj , k ) , 0 , infty , 'RelTol' , RTol );
%         AA_alt_1( ii + 1 , jj + 1 ) = integral( @(k) aa_fun( ii , jj , k ) , 0 , 10 * max( ii , jj ) , 'RelTol' , RTol );
%         AA_alt_2( ii + 1 , jj + 1 ) = integral( @(k) aa_fun_alt( ii , jj , k ) , 10 * max( ii , jj ) , infty , 'RelTol' , RTol );
%     end
% end

% AA = AA + AA' - diag(AA);
AA_alt_2_sin( 1 , 1 ) = 0;
AA_alt = AA_alt_1 + AA_alt_2_1 + AA_alt_2_sin + AA_alt_2_cos;
% AA_alt = AA_alt_1 + AA_alt_2_1;
% AA_alt = AA_alt_2 + AA_alt' - diag(AA_alt);

aa = linsolve( AA , BB );
aa_alt = linsolve( AA_alt , BB );

1i * aa(1)

1i * aa_alt(1)

[ - imag(aa(1)) * eta ( real( aa(1) ) - 1 / 3 ) * eta ]

[ -imag( aa_alt(1) ) * eta ( real( aa_alt(1) ) - 1 / 3 ) * eta ]

[ 0.8179065673764463 + log(eta) * 0.1981125557583434 1.0154472141585995 + log(eta) * 0.2186193034391346 ]

2 * 1.32 * exp( 1i * 0.27 *pi )

% 16 * exp( 1i * 0.25 *pi ) / ( 3 * pi )
% 
% [ -( imag(aa(1)) * eta^2 + 2 ) / eta real( aa(1) ) * eta  ]
% 
% [ - ( imag( aa_alt(1) ) * eta^2 + 2 ) / eta real( aa_alt(1) ) * eta ]

error_real = 100* abs( real( aa(1) ) - real( aa_alt(1) ) ) / real( aa(1) ) 
error_imag = 100* abs( imag( aa(1) ) - imag( aa_alt(1) ) ) / imag( aa(1) )


function R_1 = R1( m , x )
    R_1 = 0;
    for i = 0 : floor( m / 2 )
        R_1 = R_1 + (-1)^i * factorial( m - i ) * gamma( 1 / 2 + m - i ) * ( x / 2 ).^( 2 * i - m) / ( factorial(i) * factorial( m - 2 * i ) * gamma( 1 / 2 + i ) );
    end
end

function R_2 = R2( m , x )
    if m == -1
        R_2 = 0;
    else
        R_2 = 0;
        for i = 0 : floor( m / 2 )
            R_2 = R_2 + (-1)^i * factorial( m - i ) * gamma( 3 / 2 + m - i ) * ( x / 2 ).^( 2 * i - m ) / ( factorial(i) * factorial( m - 2 * i ) * gamma( 3 / 2 + i ) ) ;
        end                
    end
end

function int = int_sin( i , j , eta , pp , RTol , n , oo )
        
    aa_fun_alt_sin = @(i,j,k) - ( 1 / pi ) .* ( 1 - k ./ sqrt( k.^2 + 1i * eta^2 ) ) .* ( R1( 2 * i , k ) .* R2( 2 * j - 1 , k ) + R1( 2 * j , k ) .* R2( 2 * i - 1 , k ) ) .* sin( 2 * k );
    aa_fun_alt_sin_r = @(i,j,k) - ( 1 / pi ) .* ( 1 - sqrt( ( 1 + sqrt( 1 + ( eta ./ k ).^4 ) ) ./ ( 2 * ( 1 + ( eta ./ k ) .^4 ) ) ) ) .* ( R1( 2 * i , k ) .* R2( 2 * j - 1 , k ) + R1( 2 * j , k ) .* R2( 2 * i - 1 , k ) ) .* sin( 2 * k );
    aa_fun_alt_sin_i = @(i,j,k) - ( 1 / pi ) .* sqrt( ( sqrt( 1 + ( eta ./ k ).^4 ) - 1 ) ./ ( 2 * ( 1 + ( eta ./ k ) .^4 ) ) ) .* ( R1( 2 * i , k ) .* R2( 2 * j - 1 , k ) + R1( 2 * j , k ) .* R2( 2 * i - 1 , k ) ) .* sin( 2 * k );

    n1 = oo * max( i + 1 , j + 1 );
    % n2 = max( oo * 10^pp * max( i + 1 , j + 1 ) , 10^pp * floor(eta) );
    % interval = n1 * pi + ( 0 : 2 * ( n2 - n1 ) ) * pi / 2;

    interval = n1 * pi + ( 0 : n + 3 ) * pi / 2;
    % interval = n1 * pi + ( 0 : n + 3 ) * pi;
       
    int_ii = zeros( 1 , n + 3 );
    int_ii_r = zeros( 1 , n + 3 );
    int_ii_i = zeros( 1 , n + 3 );

    psi = zeros( 1 , n + 2 );
    psi_r = zeros( 1 , n + 2 );
    psi_i = zeros( 1 , n + 2 );

    F = zeros( 1 , n + 2 );
    F_r = zeros( 1 , n + 2 );
    F_i = zeros( 1 , n + 2 );

    M = zeros( n + 2 , n + 2 );
    M_r = zeros( n + 2 , n + 2 );
    M_i = zeros( n + 2 , n + 2 );

    N = zeros( n + 2 , n + 2 );
    N_r = zeros( n + 2 , n + 2 );
    N_i = zeros( n + 2 , n + 2 );

    int_ii = arrayfun( @(ii) integral( @(k) aa_fun_alt_sin(i,j,k) , interval(ii) , interval(ii + 1) , 'RelTol' , RTol ) , 1 : n + 3 );
    int_ii_r = arrayfun( @(ii) integral( @(k) aa_fun_alt_sin_r(i,j,k) , interval(ii) , interval(ii + 1) , 'RelTol' , RTol ) , 1 : n + 3 );
    int_ii_i = arrayfun( @(ii) integral( @(k) aa_fun_alt_sin_i(i,j,k) , interval(ii) , interval(ii + 1) , 'RelTol' , RTol ) , 1 : n + 3 );

    F = arrayfun( @(jj) sum( int_ii( 1 : jj ) ) , 1 : n + 2 );
    F_r = arrayfun( @(jj) sum( int_ii_r( 1 : jj ) ) , 1 : n + 2 );
    F_i = arrayfun( @(jj) sum( int_ii_i( 1 : jj ) ) , 1 : n + 2 );

    M( 1 , 1 : n + 2 ) = F( 1 : n + 2 ) ./ int_ii( 2 : n + 3 ); 
    M_r( 1 , 1 : n + 2 ) = F_r( 1 : n + 2 ) ./ int_ii_r( 2 : n + 3 ); 
    M_i( 1 , 1 : n + 2 ) = F_i( 1 : n + 2 ) ./ int_ii_i( 2 : n + 3 ); 

    N( 1 , 1 : n + 2 ) = 1 ./ int_ii( 2 : n + 3 );
    N_r( 1 , 1 : n + 2 ) = 1 ./ int_ii_r( 2 : n + 3 );
    N_i( 1 , 1 : n + 2 ) = 1 ./ int_ii_i( 2 : n + 3 );
    
    for kk = 2 : n + 2
        for jj = 1 : n + 2 - kk + 1
            M( kk , jj ) = ( M( kk - 1 , jj ) - M( kk - 1 , jj + 1 ) ) / ( 1 / interval( jj + 1 ) - 1 / interval( jj + kk + 1 ) );
            M_r( kk , jj ) = ( M_r( kk - 1 , jj ) - M_r( kk - 1 , jj + 1 ) ) / ( 1 / interval( jj + 1 ) - 1 / interval( jj + kk + 1 ) );
            M_i( kk , jj ) = ( M_i( kk - 1 , jj ) - M_i( kk - 1 , jj + 1 ) ) / ( 1 / interval( jj + 1 ) - 1 / interval( jj + kk + 1 ) );
            N( kk , jj ) = ( N( kk - 1 , jj ) - N( kk - 1 , jj + 1 ) ) / ( 1 / interval( jj + 1 ) - 1 / interval( jj + kk + 1 ) );
            N_r( kk , jj ) = ( N_r( kk - 1 , jj ) - N_r( kk - 1 , jj + 1 ) ) / ( 1 / interval( jj + 1 ) - 1 / interval( jj + kk + 1 ) );
            N_i( kk , jj ) = ( N_i( kk - 1 , jj ) - N_i( kk - 1 , jj + 1 ) ) / ( 1 / interval( jj + 1 ) - 1 / interval( jj + kk + 1 ) );
        end
    end
    
    int = M( n + 2 , 1 ) / N( n + 2 , 1 );
    int_r = M_r( n + 2 , 1 ) / N_r( n + 2 , 1 );
    int_i = M_i( n + 2 , 1 ) / N_i( n + 2 , 1 );
    % int = int_r + 1i * int_i;


    % int_ii = zeros( 1 , 2 * ( N2 - N1 ) );

    % int_ii = arrayfun( @(ii) integral( @(k) aa_fun_alt_sin(i,j,k) , interval(ii) , interval(ii + 1) , 'RelTol' , RTol ) , 1 : 2 * ( N2 - N1 ) );

    % int = sum( int_ii );   
    
    % int = 0;
    % 
    % for ii = 1 : 2 * ( N2 - N1 )
    %     int = int + integral( @(k) aa_fun_alt_sin(i,j,k) , interval(ii) , interval(ii + 1) , 'RelTol' , RTol );
    % end

end

function int = int_cos( i , j , eta , pp , RTol , n , oo )

    aa_fun_alt_cos = @(i,j,k) - ( 1 / pi ) .* ( 1 - k ./ sqrt( k.^2 + 1i * eta^2 ) ) .* ( R1( 2 * i , k ) .* R1( 2 * j , k ) - R2( 2 * i - 1 , k ) .* R2( 2 * j - 1 , k ) ) .* cos( 2 * k );
    aa_fun_alt_cos_r = @(i,j,k) - ( 1 / pi ) .* ( 1 - sqrt( ( 1 + sqrt( 1 + ( eta ./ k ).^4 ) ) ./ ( 2 * ( 1 + ( eta ./ k ) .^4 ) ) ) ) .* ( R1( 2 * i , k ) .* R1( 2 * j , k ) - R2( 2 * i - 1 , k ) .* R2( 2 * j - 1 , k ) ) .* cos( 2 * k );
    aa_fun_alt_cos_i = @(i,j,k) - ( 1 / pi ) .* sqrt( ( sqrt( 1 + ( eta ./ k ).^4 ) - 1 ) ./ ( 2 * ( 1 + ( eta ./ k ) .^4 ) ) ) .* ( R1( 2 * i , k ) .* R1( 2 * j , k ) - R2( 2 * i - 1 , k ) .* R2( 2 * j - 1 , k ) ) .* cos( 2 * k );

    n1 = oo * max( i + 1 , j + 1 );
    % n2 = max( oo * 10^pp * max( i + 1 , j + 1 ) , 10^pp * floor(eta) );
    % interval = n1 * pi + ( 0 : 2 * ( n2 - n1 ) ) * pi / 2;

    interval(1) = n1 * pi;
    interval(2) = n1 * pi + pi / 4;
    interval( 3 : n + 4 ) = interval(2) + ( 1 : n + 2 ) * pi / 2;
    % interval = n1 * pi + ( 0 : n + 3 ) * pi / 2;
    % interval = n1 * pi + ( 0 : n + 3 ) * pi;


    int_ii = zeros( 1 , n + 3 );
    int_ii_r = zeros( 1 , n + 3 );
    int_ii_i = zeros( 1 , n + 3 );

    psi = zeros( 1 , n + 2 );
    psi_r = zeros( 1 , n + 2 );
    psi_i = zeros( 1 , n + 2 );

    F = zeros( 1 , n + 2 );
    F_r = zeros( 1 , n + 2 );
    F_i = zeros( 1 , n + 2 );

    M = zeros( n + 2 , n + 2 );
    M_r = zeros( n + 2 , n + 2 );
    M_i = zeros( n + 2 , n + 2 );

    N = zeros( n + 2 , n + 2 );
    N_r = zeros( n + 2 , n + 2 );
    N_i = zeros( n + 2 , n + 2 );

    int_ii = arrayfun( @(ii) integral( @(k) aa_fun_alt_cos(i,j,k) , interval(ii) , interval(ii + 1) , 'RelTol' , RTol ) , 1 : n + 3 );
    int_ii_r = arrayfun( @(ii) integral( @(k) aa_fun_alt_cos_r(i,j,k) , interval(ii) , interval(ii + 1) , 'RelTol' , RTol ) , 1 : n + 3 );
    int_ii_i = arrayfun( @(ii) integral( @(k) aa_fun_alt_cos_i(i,j,k) , interval(ii) , interval(ii + 1) , 'RelTol' , RTol ) , 1 : n + 3 );

    F = arrayfun( @(jj) sum( int_ii( 1 : jj ) ) , 1 : n + 2 );
    F_r = arrayfun( @(jj) sum( int_ii_r( 1 : jj ) ) , 1 : n + 2 );
    F_i = arrayfun( @(jj) sum( int_ii_i( 1 : jj ) ) , 1 : n + 2 );

    M( 1 , 1 : n + 2 ) = F( 1 : n + 2 ) ./ int_ii( 2 : n + 3 ); 
    M_r( 1 , 1 : n + 2 ) = F_r( 1 : n + 2 ) ./ int_ii_r( 2 : n + 3 ); 
    M_i( 1 , 1 : n + 2 ) = F_i( 1 : n + 2 ) ./ int_ii_i( 2 : n + 3 ); 

    N( 1 , 1 : n + 2 ) = 1 ./ int_ii( 2 : n + 3 );
    N_r( 1 , 1 : n + 2 ) = 1 ./ int_ii_r( 2 : n + 3 );
    N_i( 1 , 1 : n + 2 ) = 1 ./ int_ii_i( 2 : n + 3 );
    
    for kk = 2 : n + 2
        for jj = 1 : n + 2 - kk + 1
            M( kk , jj ) = ( M( kk - 1 , jj ) - M( kk - 1 , jj + 1 ) ) / ( 1 / interval( jj + 1 ) - 1 / interval( jj + kk + 1 ) );
            M_r( kk , jj ) = ( M_r( kk - 1 , jj ) - M_r( kk - 1 , jj + 1 ) ) / ( 1 / interval( jj + 1 ) - 1 / interval( jj + kk + 1 ) );
            M_i( kk , jj ) = ( M_i( kk - 1 , jj ) - M_i( kk - 1 , jj + 1 ) ) / ( 1 / interval( jj + 1 ) - 1 / interval( jj + kk + 1 ) );
            N( kk , jj ) = ( N( kk - 1 , jj ) - N( kk - 1 , jj + 1 ) ) / ( 1 / interval( jj + 1 ) - 1 / interval( jj + kk + 1 ) );
            N_r( kk , jj ) = ( N_r( kk - 1 , jj ) - N_r( kk - 1 , jj + 1 ) ) / ( 1 / interval( jj + 1 ) - 1 / interval( jj + kk + 1 ) );
            N_i( kk , jj ) = ( N_i( kk - 1 , jj ) - N_i( kk - 1 , jj + 1 ) ) / ( 1 / interval( jj + 1 ) - 1 / interval( jj + kk + 1 ) );
        end
    end
    
    int = M( n + 2 , 1 ) / N( n + 2 , 1 );
    int_r = M_r( n + 2 , 1 ) / N_r( n + 2 , 1 );
    int_i = M_i( n + 2 , 1 ) / N_i( n + 2 , 1 );
    % int = int_r + 1i * int_i;

   
    % int_ii = zeros( 1 , 2 * ( n2 - n1 ) );

    % int_ii = arrayfun( @(ii) integral( @(k) aa_fun_alt_cos(i,j,k) , interval(ii) , interval(ii + 1) , 'RelTol' , RTol ) , 1 : 2 * ( N2 - N1 ) );
    
    % int = sum( int_ii );
    
    % int = 0;
    % 
    % for ii = 1 : 2 * ( N2 - N1 )
    %     int = int + integral( @(k) aa_fun_alt_cos(i,j,k) , interval(ii) , interval(ii + 1) , 'RelTol' , RTol );
    % end

end