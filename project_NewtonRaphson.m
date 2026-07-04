


clc
clear all

A1 = 4.06245;
A2 = 4.07857;
B1 = 1430.377;
B2 = 1501.268;
C1 = -71.355;
C2 = -78.67;


xd = 0.85;
xb = 0.25;

F_N=40;
F_D = 25;

xf = F_N/(F_N+F_D);
[X1,Y1] = xydata(A1,B1,C1,A2,B2,C2);

yfe = find_y(xf,Y1,X1);

slope=(yfe-xd)/(xf-xd);

rmin=slope/(1-slope);

R = linspace(1,8,100);

for i = 1:length(R)
    r=R(i);
    x=xd;
    j=0;
    % Taking feed as saturated liquid: slope of q-line = inf
    xfr = r/(r+1)*xf + 1/(r+1)*xd;
    num1=0;
    num2=0;
    N=0;
while x>xb
    j=j+1;
    if (x>xf)
        y_trays(i,j) = r/(r+1)*x + 1/(r+1)*xd;
        N=N+1;
    else
        y_trays(i,j) = xb + (xfr - xb)/(xf - xb)*(x-xb);
        N=N+1;
    end
    x_trays(i,j) = find_x(y_trays(i,j),Y1,X1);
    x=x_trays(i,j);
end
N=N-1+(y_trays(i,j)-xb)/(y_trays(i,j-1)-y_trays(i,j));
N_trays(i) = N;
end
% graph of reflux ratio vs no. of trays at that particular r
 plot(R,N_trays)

function x=find_x(y,Y1,X1)
for i=1:99
    if y>Y1(i) && y<Y1(i+1)
        y1 = Y1(i);y2=Y1(i+1);
        x1 = X1(i);x2=X1(i+1);
        x=x1 + (y-y1)*(x2-x1)/(y2-y1);
    end
end
end

function y=find_y(x,Y1,X1)
for i=1:99
    if x>X1(i) && x<X1(i+1)
        y1 = Y1(i);y2=Y1(i+1);
        x1 = X1(i);x2=X1(i+1);
        y=y1 + (x-x1)*(y2-y1)/(x2-x1);
    end
end
end

%% function X1,Y1
 function [X1,Y1] = xydata(A1,B1,C1,A2,B2,C2)
% A1 = 4.06245;
% A2 = 4.07857;
% B1 = 1430.377;
% B2 = 1501.268;
% C1 = -71.355;
% C2 = -78.67;
T = 320;
T_old = 320;

tol = 1e-4;
max_itr = 100;

T_arr = zeros(1,100);
P = 1.01325;
X1=linspace(0,1,100);
for j=1:100
    x1 = X1(j);
 for i = 1:max_itr
    f(j) = (10^(A1-B1/(C1+T)))*x1 - (10^(A2-B2/(C2+T)))*x1 + 10^(A2-B2/(C2+T))- P;
    df(j) = log(10)*((10^(A1-B1/(C1+T)))*B1/(C1+T)^2-(10^(A2-B2/(C2+T)))*B2/(C2+T)^2)*x1 + log(10)*(10^(A2-B2/(C2+T)))*B2/(C2+T)^2;

    T = T - f(j)/df(j);
    err = abs(T-T_old);
    T_old = T;

    if(tol>err)
        break;
    end
 end
 T_arr(j) = T;
 P1(j) = 10^(A1-B1/(C1+T));
 Y1(j) = P1(j)*X1(j)/P;
end

plot(X1,Y1);

 end

 %% gauss elimination
 function x = gausseliminationwithpartialpivoting(A,b)
% A = nxn matrix
% b = nx1 matrix
A =[0.85 0.25; 0.15 0.75];
b = [40  25];
n = length(b);
 x = zeros(n,1);
 %partial pivoting
 for k = 1:n-1
     %look for a bigger pivot
     Amax = A(k,k);
     swap_row = k;
     for i = k+1:n
         if abs(A(i,k)) > abs(Amax)
             Amax = A(i,k);
             swap_row = i;
         end 
     end
     %exchange row if true
     if swap_row ~= k
         old_pivot(i,:) = A(k,:);
         old_b = b(k);
         A(k,:) = A(swap_row,:);
         A(swap_row,:) = old_pivot(i,:);
         b(k) = b(swap_row);
         b(swap_row) = old_b;
     end
     % forward elimination
     for i = k+1:n
         MF = A(i,k)/A(k,k);
         for j= k+1:n
             A(i,j) = A(i,j)-MF*A(k,j);
         end
         b(i) = b(i) -MF*b(k);
     end
 end
 % backward substitution
 x(n) = b(n)/A(n,n);
 for i = n-1:-1:1
     F = b(i);
     for j = i+1:n
         F = F-A(i,j)*x(j);
     end
     x(i) = F/A(i,i);
 end

disp(x);
 end