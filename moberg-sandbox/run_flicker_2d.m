function [x,y,t,hist_e,hist_i,t_store] = run_flicker_2d(forcing_e, forcing_i, par, Ue, Ui)
    N = par.N;  dt = par.dt;
    tau_e = par.tau_e;  tau_i = par.tau_i;
    a_ee = par.a_ee;  a_ei = par.a_ei;  a_ie = par.a_ie;  a_ii = par.a_ii;
    th_e = par.th_e;  th_i = par.th_i;
    sig_e = par.sig_e;
    sig_i = par.sig_ratio*par.sig_e;

    % spatial grid (square domain, centered at zero)
    dx = par.Ldom/N;
    x = (0:N-1)*dx - par.Ldom/2;
    y = x;
    [X,Y] = meshgrid(x,y);
    dA = dx^2; % area element

    % time
    t = 0:dt:par.tEnd;
    M = numel(t);

    assert(isequal(size(Ue),[N N]) && isequal(size(Ui),[N N]), 'Ue0 and Ui0 must be N x N matrices (N = %d)', N);

    F = @(u) 1./(1+exp(-u));
    Kern = @(X,Y,s) exp(-(X.^2+Y.^2)/s^2)/(pi*s^2);   % 2D normalized Gaussian

    % kernels in Fourier space (ifftshift works on matrices: moves peak to (1,1))
    Ke_hat = fft2(ifftshift(Kern(X,Y,sig_e)));
    Ki_hat = fft2(ifftshift(Kern(X,Y,sig_i)));

    if par.verbose
        fprintf('kernel norm (≈1): %.4f\n', sum(sum(Kern(X,Y,sig_e)))*dA);
        fprintf('uniform gain (≈1): %.4f\n', real(Ke_hat(1,1))*dA);
        fprintf('max imag (≈0): %.2e\n', max(abs(imag(Ke_hat(:)))));
    end

    % storage: only keep frames after t_store_start, every "stride" steps
    t_store_start = par.t_store_start;  
    stride = par.store_stride;             
    store_idx = find(t >= t_store_start);
    store_idx = store_idx(1:stride:end);
    t_store = t(store_idx);
    hist_e = zeros(N,N,numel(store_idx),'single');
    hist_i = zeros(N,N,numel(store_idx),'single');
    s = 1;

    for k = 1:M
        Ie = forcing_e(t(k), X, Y);
        Ii = forcing_i(t(k), X, Y);

        KeUe = dA*real(ifft2(fft2(Ue).*Ke_hat));
        KiUi = dA*real(ifft2(fft2(Ui).*Ki_hat));

        Ue = Ue + dt/tau_e*(-Ue + F(a_ee*KeUe - a_ie*KiUi - th_e + Ie));
        Ui = Ui + dt/tau_i*(-Ui + F(a_ei*KeUe - a_ii*KiUi - th_i + Ii));

        if s <= numel(store_idx) && k == store_idx(s)
            hist_e(:,:,s) = Ue;
            hist_i(:,:,s) = Ui;
            s = s + 1;
        end
    end
end