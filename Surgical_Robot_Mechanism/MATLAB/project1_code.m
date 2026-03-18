clc; clear;
format short g

syms th1 th2 th3 th4 real

%Test Values
th1 = 10;
th2 = 40;
th3 = 15;
th4 = 45;
lp = 20;

function [P, ep, valid, singular, singular_type] = FK_RCM(th1,th2,th3,th4,lp)

valid = 1;
singular = 0;
singular_type = 0;   % 0 = none
P  = [NaN; NaN; NaN];
ep = [NaN; NaN; NaN];

%case 3
%Constants (decided on the model)
l_O = 56.78;
l2 = 37.9;
l1 = 44.22;
l3 = 15.4; 
phi0 = 43.02;

tol = 1e-3;   % tolerance for singularity checks

%Sin and Cosine
s1 = sind(th1);
s2 = sind(th2);
s3 = sind(th3);
s4 = sind(th4);
c1 = cosd(th1);
c2 = cosd(th2);
c3 = cosd(th3);
c4 = cosd(th4);

%Orientation of AiCi
alpha1 = atan2d(l1*s1 + l2*s2,l1*c1 + l2*c2);
alpha2 = atan2d(l1*s3 + l2*s4,l1*c3 + l2*c4);

%Length of AiCi
l_ac1 = sqrt(l1^2 + l2^2 + 2*l1*l2*cosd(th1 - th2));
l_ac2 = sqrt(l1^2 + l2^2 + 2*l1*l2*cosd(th3 - th4));

%Distance from OEi along needle axis
L1 = sqrt(l_ac1^2 + l_O^2 - 2*l_ac1*l_O*cosd(alpha1) - l3^2);
L2 = sqrt(l_ac2^2 + l_O^2 - 2*l_ac2*l_O*cosd(alpha2) - l3^2);

%Distance from OCi
l_OC1 = sqrt(L1^2 + l3^2);
l_OC2 = sqrt(L2^2 + l3^2);

%Branch Angular constraints
nu1 = atan2d(l1*s1+l2*s2 , l_O - (l1*c1 + l2*c2)) + asind(l3/l_OC1);
nu2 = atan2d(l1*s3+l2*s4,l_O - (l1*c3 + l2*c4)) + asind(l3/l_OC2);

%unit shaft direction 
ex = (cosd(nu1) + cosd(nu2))/(2*cosd(phi0));
ey = (cosd(nu1) - cosd(nu2))/(2*sind(phi0));

pa = [cosd(phi0), sind(phi0), 0];
pb = [cosd(phi0), -sind(phi0), 0];

check_ez = 1 - ex^2 - ey^2;

if check_ez < 0
    %Invalid configuration. Not a real ez exists
    valid = 0;

elseif abs(l3/l_OC1) > 1 || abs(l3/l_OC2) > 1
    %Invalid configuration
    valid = 0;

elseif valid == 1
    ez = sqrt (1 - ex^2 - ey^2);
    %Shaft - direction vector
    ep = [ex; ey; ez];
    %Needle (tool tip) position
    P = lp * ep;


    %Type 1: branches coplanar
    if abs(nu1 - nu2) < tol
        singular = 1;
        singular_type = 1;
    end

    % Type 2: OP collinear with OA_i
    if abs(dot(ep, pa') - 1) < tol || abs(dot(ep, pb') - 1) < tol
        singular = 1;
        singular_type = 2;
    end

    % Type 3: theta_(2i-1) = theta_(2i)
    if abs(th1 - th2) < tol || abs(th3 - th4) < tol
        singular = 1;
        singular_type = 3;
    end

    % Type 4: theta_(2i-1) - theta_(2i) = 180 deg
    if abs(abs(th1 - th2) - 180) < tol || abs(abs(th3 - th4) - 180) < tol
        singular = 1;
        singular_type = 4;
    end

end

%Checks
% norm_ep = norm(ep);
% norm_P = norm(P);
% P_check = P/norm_P;
% check1 = dot(pa, ep);
% cosd(nu1);
% check2 = dot(pb, ep);
% cosd(nu2);

end


points = [];
singular_points = [];

% singularity counters
sing_count_total = 0;
sing_count_type1 = 0;
sing_count_type2 = 0;
sing_count_type3 = 0;
sing_count_type4 = 0;

for th1 = 0:5:90
for th2 = 0:5:90
for th3 = 0:5:90
for th4 = 0:5:90

    [P, ep, valid, singular, singular_type] = FK_RCM(th1, th2, th3, th4, lp);

    if valid
        points = [points; P']; % Store the position in points

        if singular
            singular_points = [singular_points; P'];
            sing_count_total = sing_count_total + 1;

            if singular_type == 1
                sing_count_type1 = sing_count_type1 + 1;
            elseif singular_type == 2
                sing_count_type2 = sing_count_type2 + 1;
            elseif singular_type == 3
                sing_count_type3 = sing_count_type3 + 1;
            elseif singular_type == 4
                sing_count_type4 = sing_count_type4 + 1;
            end
        end
    end

end
end
end
end

check = size(points)

fprintf('Total singular configurations found: %d\n', sing_count_total);
fprintf('Type 1 (branches coplanar): %d\n', sing_count_type1);
fprintf('Type 2 (OP collinear with OA_i): %d\n', sing_count_type2);
fprintf('Type 3 (theta_(2i-1) = theta_(2i)): %d\n', sing_count_type3);
fprintf('Type 4 (theta_(2i-1) - theta_(2i) = 180 deg): %d\n', sing_count_type4);

% Plot workspace
figure;
scatter3(points(:,1), points(:,2), points(:,3), 12, 'filled');
hold on;

% plot singular points in different color
if ~isempty(singular_points)
    %scatter3(singular_points(:,1), singular_points(:,2), singular_points(:,3), 20, 'r', 'filled');
end

plot3(0,0,0,'ro','MarkerSize',10,'LineWidth',2);
[xs,ys,zs] = sphere(30);
surf(20*xs,20*ys,20*zs,'FaceAlpha',0.1,'EdgeColor','none')
grid on;
axis equal;
xlabel('X');
ylabel('Y');
zlabel('Z');
title('RCM Mechanism Workspace at Fixed tip distance: 20');
view(35, 25);
legend('Workspace points','RCM point')