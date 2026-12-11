%% correlations_from_cleaned.m
% Cross-correlation C12(tau)

clear all; clc;
close all
%% ------------------------- SETTINGS -------------------------
%fname   = 'results/task_00001_trajectory.csv';
fname   = 'trajectory_N3_alpha0.001_FoverFc0.2.csv';
T   = readtable(fname);

%% ------------------------- LOAD -------------------------
X1 = T.particle_1_position;  
X2 = T.particle_2_position;  
X3 = T.particle_3_position;
% dt = 1e-5;        % s per frame (13 ms)
dt = mean(diff(T.time));    % actual time between saved frames
t = T.time;

plot(X1);
hold on
plot(X2)
plot(X3)
%%
start = 5000
x1 = X1(start:end);
x2 = X2(start:end);
x3 = X3(start:end);

deltaN = 10;
deltaT = deltaN*dt;

v1 = (x1(1+deltaN:end) - x1(1:end-deltaN))/deltaT;
v2 = (x2(1+deltaN:end) - x2(1:end-deltaN))/deltaT;
v3 = (x3(1+deltaN:end) - x3(1:end-deltaN))/deltaT;

corrV12 = mean(v1.*v2)/(sqrt(mean(v1.^2))*sqrt(mean(v2.^2)));

%%
s = -100:1:100;
function c = lagcorr(a, b, lag)
% c = corr of a(t) with b(t+lag); peak at +lag => a leads
if lag >= 0
    aa = a(1:end-lag);   bb = b(1+lag:end);
else
    aa = a(1-lag:end);   bb = b(1:end+lag);
end
c = mean(aa.*bb) / (sqrt(mean(aa.^2)) * sqrt(mean(bb.^2)));
end
corrV12ByLag = arrayfun(@(l) lagcorr(v1, v2, l), s);
%%
close all
plot(s*dt, corrV12ByLag, 'o-')
xlabel('\tau (s)'); ylabel('C_{12}(\tau)  (normalised)')
title('v1(t) v2(t+\tau):  peak at \tau>0 => particle 1 leads')
grid on
fprintf('C12(0) = %.4f\n', corrV12);
