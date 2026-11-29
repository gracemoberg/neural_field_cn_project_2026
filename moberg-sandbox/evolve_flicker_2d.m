clear; clc;
par = default_par();
par.tEnd = 2000;
par.t_store_start = 1500;
par.store_stride = 5;       % store every 5th step to save memory

A = 0.8; T = 55; q = 0;
H = @(y) double(y>0);
S0 = @(t) A*H(sin(2*pi*t/T) - 0.8);

% forcing handles now take (t,X,Y)
forcing_e = @(t,X,Y) S0(t);
forcing_i = @(t,X,Y) q*S0(t);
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