%%
close all
clear all
clc
format long

infty = 1e6;
RTol = 1e-12;

N_lambda = 8;
beta1 = 10.^linspace( -2 , 6 , N_lambda + 1 );
lambda = sqrt(beta);

m = 105;
n = 50;
  
N_phi = 27;
eps1 = linspace( 0.01 , 0.1 , 10 );
eps2 = linspace( 0.12 , 0.2 , 5 );
eps3 = linspace( 0.25 , 0.8 , 12 );
eps = [0 eps1 eps2 eps3];

%%
BB_0 = zeros(m,1);
BB_0(1) = 1;

for jj = 1 : N_lambda + 1

AA_0 = zeros(m,m);

AA_fun_0 = @(i,j,k) k .* ( 1 - k ./ sqrt( k.^2 + 1i * lambda(jj)^2 ) ) .* besselj( 2 * i + 0.5 , k ) .* besselj( 2 * j + 0.5 , k );

parfor ii = 0 : m - 1

AA_0(ii+1,:) = arrayfun(@(i,j) integral( @(k) AA_fun_0(i,j,k) , 0 , infty , 'RelTol' , RTol ) , ii * ones(1,m) , 0 : m - 1 );

end
%%%%%%%%%ModificationStart%%%%%%%%%
a_coeff = linsolve( AA_0 , BB_0 );
a_coeff1(:,jj) = a_coeff;
a_coeff2(jj) = a_coeff(1);

gamma_expr = gamma(1:m)' ./ gamma(0.5:m-0.5)';
gamma_expr((end-4):end,:)=[zeros];

pp_coeff(:,jj) = a_coeff .* gamma(1:m)' ./ gamma(0.5:m-0.5)';
%%%%%%%%%ModificationEnd%%%%%%%%%%%
aa_0 = sqrt( 2 / pi ) * linsolve( AA_0 , BB_0 );
F_0(jj) = - 4 * sqrt( 2 * pi ) * 1i * lambda(jj)^2 * aa_0(1);

%pp_0_o(jj) = sqrt(2) * sum( aa_0 .* gamma(1:m)' ./ gamma(0.5:m-0.5)' );
pp_0_o(jj) = sqrt(2) * sum( aa_0 .* gamma_expr );
p_0_o(jj) = 1i * lambda(jj)^2 * pp_0_o(jj);

F_0_low = - 16 * ( 1 + 8 * lambda .* exp( 1i * pi / 4 ) / ( 3 * pi ) );
% F_0_high = - 16 * ( 1i * lambda.^2 / 6 + 2 * exp( 1i * pi / 12 ) .* lambda );
F_0_high = - 16 * ( 1i * lambda.^2 / 6 + 1.32 * exp( 1i * 0.27 * pi ) .* lambda );

end


%%
BB_1_0 = zeros(n,1);
BB_1_0(1) = 1;

for kk = 2 : N_phi + 1 

for jj = 1 : N_lambda + 1

AA_1_0 = zeros(n,n);

AA_fun_1_0 = @(i,j,k) besselj( 2 * i + 0.5 , k ) .* besselj( 2 * j + 0.5 , k ) ./ ( k .* ( 1 - k ./ sqrt( k.^2 + 1i * ( eps(kk) .* lambda(jj) ).^2 ) ) );

parfor ii = 0 : n - 1

AA_1_0(ii+1,:) = arrayfun(@(i,j) integral( @(k) AA_fun_1_0(i,j,k) , 0 , infty , 'RelTol' , RTol ) , ii * ones(1,n) , 0 : n - 1 );

end
%%%%%%%%%%%%%%ModificationStart%%%%%%%%%%
b_coeff = linsolve( AA_1_0 , BB_1_0 );
b_coeff2(:,kk) = b_coeff;
b_coeff1(kk) = b_coeff(1);
%%%%%%%%%%%%%%ModificationEnd%%%%%%%%%%%%
bb_1_0 = - sqrt( 2 * eps(kk) / pi ) * pp_0_o(jj) * linsolve( AA_1_0 , BB_1_0 );

q_1_0 (kk,jj) = 2 * pi * sqrt( 2 * eps(kk) / pi ) * bb_1_0(1);

F_1_0(kk,jj) = - 2 * p_0_o(jj) * q_1_0 (kk,jj);

end

F(kk,:) = F_0 + F_1_0(kk,:);

F_low(kk,:) = - 16 * ( 1 - 4 * eps(kk)^3 / ( 3 * pi^2 ) ) ...
          * ( 1 + 16 * ( 1 - 4 * eps(kk)^3 / ( 3 * pi^2 ) ) ...
                  * lambda .* exp( 1i * pi / 4 ) / ( 6 * pi ) );

F_high(kk,:) = - 1i * lambda.^2 * ( 8 / 3 ) * ( 1 - 12 * eps(kk) / pi^2 );

end

F(1,:) = F_0;
F_low(1,:) = - 16 * ( 1 + 16 * lambda .* exp( 1i * pi / 4 ) / ( 6 * pi ) );
F_high(1,:) = - 1i * lambda.^2 * ( 8 / 3 );

Cd = - real(F);
Ca = - imag(F);
