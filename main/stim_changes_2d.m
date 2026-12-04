clear; clc;
par = default_par();
par.tEnd = 6000;
par.t_store_start = 5500;
par.store_stride = 50;   

% video controls
par.live_video = false;    % display simulation live
par.save_video = false;   % save animation to MP4% store every 5th step to save memory
par.video_framerate = 15;

A = 0.8; T = 120; q = 0;
H = @(y) double(y>0);
%S0 = @(t,x,y) A*H(sin(2*pi*t/T) - 0.8) + 0.1*(sin(0.5*(x*cos(pi/4) + y*sin(pi/4))));
S0 = @(t,x,y) A*H(sin(2*pi*t/T) - 0.8)*(1+((x+y)/80).^2);
%S0 = @(t,x,y) sin(2*pi*t/T) - 0.8;
%S0 = @(t,x,y) A*H(sin(2*pi*sqrt(t)/T));
%S0 = @(t,x,y) A*H(sin(2*pi*t/T)-0.8)*exp(-((x+y).^2)/80);
%S0 = @(t,x,y) A*H(sin(2*pi*t/T)-0.8)*(sin((x+y)/40)).^2;
%S0 = @(t,x,y) A;
%S0 = @(t) A*H(exp(sin(4*pi*t^(3/2)/T))-1.5);

% forcing handles now take (t,X,Y)
forcing_e = @(t,X,Y) S0(t,X,Y);
forcing_i = @(t,X,Y) q*S0(t,X,Y);
% spatial forcing example:
% forcing_e = @(t,X,Y) S0(t).*(1 + 0.1*cos(2*pi*4*X/par.Ldom));

rng(7);
Ue0 = rand(par.N,par.N);
Ui0 = rand(par.N,par.N);

tic
[x,y,t,hist_e,hist_i,t_store] = run_flicker_2d(forcing_e, forcing_i, par, Ue0, Ui0);
fprintf('run_flicker_2d took %.1f s\n', toc);

% view a few snapshots instead of a space-time image
figure;
idx = round(linspace(1, numel(t_store), 4));
for j = 1:4
    subplot(2,2,j);
    imagesc(x, y, hist_e(:,:,idx(j))); axis xy image; colorbar
    title(sprintf('U_e, t = %.0f ms', t_store(idx(j))));
end

% pattern measure: deviation from spatial mean, averaged over last 10 periods
dx = x(2)-x(1);
last = t_store > par.tEnd - 10*T;
Dvals = zeros(1,nnz(last));
frames = find(last);
for j = 1:numel(frames)
    U = hist_e(:,:,frames(j));
    Dvals(j) = sum(abs(U(:) - mean(U(:)))) * dx^2;
end
D = mean(Dvals)