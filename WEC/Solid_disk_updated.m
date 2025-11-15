close all
clear all
clc
format long

% NN = 16;
% eta = 10.^linspace( -3 , 1 , NN + 1 );
NN = 0;
% eta = sqrt(1e4);

infty = 1e7;

m = 15; 

RTol = 1e-12;

BB = zeros(m,1);
BB(1) = 1;

for jj = 1 : NN + 1

AA = zeros(m,m);

% aa_fun = @(i,j,k) k .* ( 1 - k ./ sqrt( k.^2 + 1i * eta(jj)^2 ) ) .* besselj( 2 * i + 1 / 2 , k ) .* besselj( 2 * j + 1 / 2 , k );

aa_fun = @(i,j,k) k .* besselj( 2 * i + 1 / 2 , k ) .* besselj( 2 * j + 1 / 2 , k );

% aa_fun = @(i,j,k) k.^2 .* besselj( 2 * i + 1 / 2 , k ) .* besselj( 2 * j + 1 / 2 , k );

% parfor ii = 0 : m - 1
for ii = 0 : m - 1    
    AA(ii+1,:) = arrayfun( @(i,j) integral( @(k) aa_fun(i,j,k) , 0 , infty , 'RelTol' , RTol ) , ii * ones(1,m) , 0 : m - 1 );
end

aa = linsolve( AA , BB );

pp_o(jj) = 2 * sum( gamma( 1 : m )' .* aa ./ gamma( 1 / 2 : m - 1/2 )' ) / sqrt(pi);

% % F(jj) = - 8 * 1i * eta(jj)^2 * aa(1)
% a_d_n (jj) = 8 * real( aa(1) );
% a_d_n_asym_low (jj) = 64 * sqrt(2) / ( 3 * pi * eta(jj) );
% a_d_n_asym_high (jj) = 8 / 3 + 16 * 1.32 * sin(0.27*pi) / eta(jj);
% b_d_n (jj) = - 8 * imag( aa(1) );
% b_d_n_asym_low (jj) = 16 / eta(jj)^2 + 64 * sqrt(2) / ( 3 * pi * eta(jj) );
% b_d_n_asym_high (jj) = 16 * 1.32 * cos(0.27*pi) / eta(jj);
end

aa(1)

% a_d_b_d_eta = [eta' a_d_n' b_d_n'];
% a_d_b_d_eta_asym = [eta' a_d_n_asym_low' a_d_n_asym_high' b_d_n_asym_low' b_d_n_asym_high'];

% figure(1)
% loglog( eta , abs(real(pp_o)) )
% 
% figure(2)
% loglog( eta , abs(imag(pp_o)) .* eta )
% 
% figure(3)
% loglog( eta , abs(real(pp_o)) )
% hold on
% loglog( eta , 2 * ones(NN+1) / pi  )
% hold off
% 
% figure(4)
% loglog( eta , abs(imag(pp_o)) )
% hold on
% loglog( eta , 13 ./ eta / 6 )
% hold off