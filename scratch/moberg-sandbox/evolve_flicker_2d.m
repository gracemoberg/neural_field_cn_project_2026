
clear; clc; close all;

par = default_par();

par.tEnd = 6000;
par.t_store_start = 5500;
par.store_stride = 25;     % store/display every 5 time steps

% video controls
par.live_video = false;    % display simulation live
par.save_video = false;   % save animation to MP4

% forcing parameters
A = 0.8;
T = 130;
q = 0;

H = @(y) double(y>0);
S0 = @(t) A*H(sin(2*pi*t/T) - 0.8);

video_dir = fullfile('2d_plots','videos');

% create directory if it does not exist
if ~exist(video_dir,'dir')
    mkdir(video_dir);
end

par.video_filename = fullfile(video_dir, sprintf('flicker_2d_simulation_T%g_tf%g.mp4', T, par.tEnd));
par.video_framerate = 15;


% forcing handles take (t,X,Y)
forcing_e = @(t,X,Y) S0(t);
forcing_i = @(t,X,Y) q*S0(t);
% spatial forcing example:
% forcing_e = @(t,X,Y) S0(t).*(1 + 0.1*cos(2*pi*4*X/par.Ldom));

% initial conditions
% rng(8);
Ue0 = rand(par.N,par.N);
Ui0 = rand(par.N,par.N);

% run simulation
tic
[x,y,t,hist_e,hist_i,t_store] = run_flicker_2d( ...
    forcing_e, forcing_i, par, Ue0, Ui0);

fprintf('run_flicker_2d took %.1f s\n',toc);

% plot initial condition
% figure('Name','Initial Condition','NumberTitle','off', ...
%     'Position',[100 100 900 900]);
% 
% imagesc(x,y,Ue0);
% axis xy image;
% xlim([x(1) x(end)]);
% ylim([y(1) y(end)]);
% 
% xlabel('x');
% ylabel('y');
% title('Initial Condition: U_e');
% colorbar;

% view a few snapshots
figure;
idx = round(linspace(1,numel(t_store),4));

for j = 1:4
    subplot(2,2,j);
    imagesc(x,y,hist_e(:,:,idx(j)));
    axis xy image;
    colorbar;
    title(sprintf('U_e, t = %.0f ms',t_store(idx(j))));
end

% pattern measure: deviation from spatial mean, averaged over last 10 periods
dx = x(2)-x(1);
last = t_store > par.tEnd - 10*T;

Dvals = zeros(1,nnz(last));
frames = find(last);

for j = 1:numel(frames)
    U = hist_e(:,:,frames(j));
    Dvals(j) = sum(abs(U(:) - mean(U(:))))*dx^2;
end

D = mean(Dvals)

% final-time plot
figure('Name','Final Time','NumberTitle','off', ...
    'Position',[1100 100 900 900]);

imagesc(x,y,hist_e(:,:,end));
axis xy image;
axis off;
title(sprintf('T = %g',T));
