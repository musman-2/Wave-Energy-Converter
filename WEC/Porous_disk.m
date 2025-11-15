close all
clear all
clc
format long

load( 'disk.mat' );
load( 'diskB.mat' );
load( 'diskPP.mat' );

NN = 1000;
% 
% eta = 10.^linspace( -5 , 5 , NN + 1 );
% eta_eps = 10.^linspace( -5 , 5 , NN + 1 );
% eps = linspace( 0 , 1 / 2 , NN+1 );

eta = 10;
eps = linspace( 0 , 1 , NN+1 );
% eps = 0.2;

eta_eps = eta .* eps;

a_d_0_star = AddedMassDisk( eta , a_d_b_d_eta );
b_d_0_star = DampingDisk( eta , a_d_b_d_eta );

[ a_d_1_star , b_d_1_star ] = CorrectionPorousDisk( eta , eps , pp_o_eta , b_0_eta_eps );

% [ a_d_norm_alt , b_d_norm_alt ] = CorrectionPorousDiskNorm( eps , eta );

a_d_star = a_d_0_star + a_d_1_star;
b_d_star = b_d_0_star + b_d_1_star;

a_d_norm = 1 + a_d_1_star ./ a_d_0_star;
a_d_norm_alt_asym = ( ( 1 - ( 12 * eps / pi^2 ) ) * eta^2 + ( 31 / 3 - 15 * eps / 2 ) * eta  ) / (  eta^2 + ( 15 / 2 ) * eta );
% a_d_norm_alt

b_d_norm = 1 + b_d_1_star ./ b_d_0_star;
b_d_norm_alt_asym = ( 8 / 3 ) * ( 9 - ( 20 * eps / 3 ) ) / ( 35 / 2 );
% b_d_norm_alt

% pp_o = OriginPressureSolidDisk( eta , pp_o_eta );
% b_0 = b0PorousDisk( eta_eps , b_0_eta_eps );

figure(1)
plot( eps , a_d_norm , 'k' )
hold on
plot( eps , a_d_norm_alt_asym , 'o' )
hold off

figure(2)
plot( eps , b_d_norm , 'k' )
hold on
plot( eps , b_d_norm_alt_asym , 'o' )
hold off

% figure(1)
% loglog( eta , real(pp_o) , 'k' )
% hold on
% loglog( pp_o_eta.eta , pp_o_eta.pp_o_real , 'o' )
% hold off
% 
% figure(2)
% loglog( eta , -imag(pp_o) , 'k' )
% hold on
% loglog( pp_o_eta.eta , -pp_o_eta.pp_o_imag , 'o' )
% hold off
% 
% figure(3)
% loglog( eta , real(b_0) , 'k' )
% hold on
% loglog( b_0_eta_eps.eta_eps , b_0_eta_eps.b_0_real , 'o' )
% hold off
% 
% figure(4)
% loglog( eta , imag(b_0) , 'k' )
% hold on
% loglog( b_0_eta_eps.eta_eps , b_0_eta_eps.b_0_imag , 'o' )
% hold off

%{
NN = 12;
eta_eps = 10.^linspace( 1 , 4 , NN + 1 );

infty = 1e6;
m = 20;
RTol = 1e-6;

BB = zeros(m,1);
BB(1) = 1;

for jj = 1 : NN + 1

AA = zeros(m,m);

aa_fun = @(i,j,k) besselj( 2 * i + 1 / 2 , k ) .* besselj( 2 * j + 1 / 2 , k ) ./ ( k .* ( 1 - k ./ sqrt( k.^2 + 1i * eta_eps(jj)^2 ) ) );

for ii = 0 : m - 1
    AA(ii+1,:) = arrayfun( @(i,j) integral( @(k) aa_fun(i,j,k) , 0 , infty , 'RelTol' , RTol ) , ii * ones(1,m) , 0 : m - 1 );
end

bb = linsolve( AA , BB );

bb_r(jj) = real( bb(1) );

bb_i(jj) = imag( bb(1) );

end

% figure(1)
% loglog( eta_eps , bb_r ./ eta_eps.^4 )

% figure(2)
% loglog( eta_eps , bb_i .* eta_eps )


figure(1)
loglog( eta_eps , bb_r )
hold on
% loglog( eta_eps , eta_eps.^4 / 20 )
loglog( eta_eps , ones(NN+1) )
hold off

figure(2)
loglog( eta_eps , bb_i )
hold on
% loglog( eta_eps , eta_eps.^2 / 6 )
loglog( eta_eps , 2 ./ eta_eps )
hold off
%}

%{

infty = 1e6;
m = 15;
n = 15;
RTol = 1e-6;

BB = zeros(m,1);
BB(1) = 1;

BBB = zeros(n,1);
BBB(1) = 1;

AA = zeros(m,m);
AAA = zeros(n,n);

aa_fun = @(i,j,k) k .* ( 1 - k ./ sqrt( k.^2 + 1i * eta^2 ) ) .* besselj( 2 * i + 1 / 2 , k ) .* besselj( 2 * j + 1 / 2 , k );
aaa_fun = @(i,j,k) besselj( 2 * i + 1 / 2 , k ) .* besselj( 2 * j + 1 / 2 , k ) ./ ( k .* ( 1 - k ./ sqrt( k.^2 + 1i * ( eps * eta )^2 ) ) );

for ii = 0 : m - 1
    AA(ii+1,:) = arrayfun( @(i,j) integral( @(k) aa_fun(i,j,k) , 0 , infty , 'RelTol' , RTol ) , ii * ones(1,m) , 0 : m - 1 );
end

for ii = 0 : n - 1
    AAA(ii+1,:) = arrayfun( @(i,j) integral( @(k) aaa_fun(i,j,k) , 0 , infty , 'RelTol' , RTol ) , ii * ones(1,n) , 0 : n - 1 );
end

aa = linsolve( AA , BB );
aaa = linsolve( AAA , BBB );

pp_o = 2 * sum( gamma( 1 : m )' .* aa ./ gamma( 1 / 2 : m - 1/2 )' ) / sqrt(pi);

corr_a_d = 1 - eps * real( pp_o * pp_o * aaa(1) ) / real( aa(1) ); 

corr_b_d = 1 - eps * imag( pp_o * pp_o * aaa(1) ) / imag( aa(1) );

%}

function a_d_star = AddedMassDisk( x , table )
   
a_d_star = ( x < 0.001 ) .*  ( 64 * sqrt(2) ./ ( 3 * pi * x ) ) ...
      + ( x > 1000 ) .* ( 8 / 3 + 20 ./ x ) ...
      + ( ( 0.001 <= x ) & ( x <= 1000) ) .* ( interp1( log10(table.eta) , table.a_d_star , log10(x) , 'spline') );
end

function b_d_star = DampingDisk( x , table )

b_d_star = ( x < 0.001 ) .*  ( 16 ./ x.^2 + 64 * sqrt(2) ./ ( 3 * pi * x ) ) ...
      + ( x > 1000 ) .* ( 17.5 ./ x ) ...
      + ( ( 0.001 <= x ) & ( x <= 1000) ) .* ( interp1( log10(table.eta) , table.b_d_star , log10(x) , 'spline' ) );
end

%%%% Asymptotic for pressre are not correct. The correct ones are reported
%%%% in the annular disk paper and asociated Matlab files.

function pp_o = OriginPressureSolidDisk( x , table )

pp_o_real = ( x < 0.01 ) .*  ( 3 ./ ( 4 * x ) ) ...
      + ( x > 1000 ) .* ( 2 / pi ) ...
      + ( ( 0.01 <= x ) & ( x <= 1000) ) .* ( interp1( log10(table.eta) , table.pp_o_real , log10(x) , 'spline') );

pp_o_imag = ( x < 0.01 ) .*  ( - 4 ./ ( pi * x.^2 ) ) ...
      + ( x > 10000 ) .* ( - 13 ./ ( 6 * x ) ) ...
      + ( ( 0.01 <= x ) & ( x <= 10000) ) .* ( interp1( log10(table.eta) , table.pp_o_imag , log10(x) , 'spline') );

pp_o = pp_o_real + 1i * pp_o_imag;
  
end

function b_0 = b0PorousDisk( x , table )

b_0_real = ( x < 0.001 ) .* ( x.^4 ./ 20 ) ...
      + ( x > 1000 ) .* ( 1 ) ...
      + ( ( 0.001 <= x ) & ( x <= 1000) ) .* ( interp1( log10(table.eta_eps) , table.b_0_real , log10(x) , 'spline') );

b_0_imag = ( x < 0.001 ) .*  ( x.^2 ./ 6 ) ...
      + ( x > 1000 ) .* ( 5 ./ ( 2 * x ) ) ...
      + ( ( 0.001 <= x ) & ( x <= 1000) ) .* ( interp1( log10(table.eta_eps) , table.b_0_imag , log10(x) , 'spline') );

b_0 = b_0_real + 1i * b_0_imag;
  
end

function [ a_d_1_star , b_d_1_star ] = CorrectionPorousDisk( eta , eps , pp_o_eta , b_0_eta_eps )

pp_o = OriginPressureSolidDisk( eta , pp_o_eta );

b_0 = b0PorousDisk( eta .* eps , b_0_eta_eps );

a_d_1_star = - 8 * eps .* real( pp_o .* pp_o .* b_0 ); 

b_d_1_star = 8 * eps .* imag( pp_o .* pp_o .* b_0 );

end

function [ a_d_norm_alt , b_d_norm_alt ] = CorrectionPorousDiskNorm( eps , eta )

infty = 1e6;
m = 15;
n = 15;
RTol = 1e-6;

BB = zeros(m,1);
BB(1) = 1;

BBB = zeros(n,1);
BBB(1) = 1;

AA = zeros(m,m);
AAA = zeros(n,n);

aa_fun = @(i,j,k) k .* ( 1 - k ./ sqrt( k.^2 + 1i * eta^2 ) ) .* besselj( 2 * i + 1 / 2 , k ) .* besselj( 2 * j + 1 / 2 , k );
aaa_fun = @(i,j,k) besselj( 2 * i + 1 / 2 , k ) .* besselj( 2 * j + 1 / 2 , k ) ./ ( k .* ( 1 - k ./ sqrt( k.^2 + 1i * ( eps * eta )^2 ) ) );

for ii = 0 : m - 1
    AA(ii+1,:) = arrayfun( @(i,j) integral( @(k) aa_fun(i,j,k) , 0 , infty , 'RelTol' , RTol ) , ii * ones(1,m) , 0 : m - 1 );
end

for ii = 0 : n - 1
    AAA(ii+1,:) = arrayfun( @(i,j) integral( @(k) aaa_fun(i,j,k) , 0 , infty , 'RelTol' , RTol ) , ii * ones(1,n) , 0 : n - 1 );
end

aa = linsolve( AA , BB );
aaa = linsolve( AAA , BBB );

pp_o = 2 * sum( gamma( 1 : m )' .* aa ./ gamma( 1 / 2 : m - 1/2 )' ) / sqrt(pi);

a_d_norm_alt = 1 - eps * real( pp_o * pp_o * aaa(1) ) / real( aa(1) ); 

b_d_norm_alt = 1 - eps * imag( pp_o * pp_o * aaa(1) ) / imag( aa(1) );

end