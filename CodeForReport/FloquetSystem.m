classdef FloquetSystem < handle
    % FLOQUETSYSTEM  Linear time-periodic system x' = A(t) x at one parameter point.
    %
    %   S = FloquetSystem(Afun, T, n)
    %   S = FloquetSystem(Afun, T, n, params, opts)
    %
    %   Afun   : function handle, Afun(t) returns the n x n system matrix
    %   T      : period
    %   n      : number of states
    %   params : struct with the parameters (only stored, for labels/export)
    %   opts   : struct with options, see FloquetSystem.defaultOpts
    %
    %   The transition matrix, the monodromy matrix, the characteristic
    %   multipliers/exponents and the Hill eigenvalue problem are computed on
    %   first use and cached, so that all methods share them.
    %
    %   Ready-made systems (static constructors):
    %     FloquetSystem.mathieuDamped(nu02, nuC2, D)  phi'' + 2D phi' + (nu0^2 + nuC^2 cos(Omega t)) phi = 0
    %     FloquetSystem.mathieuUndamped(w, eps)       x'' + (w^2 + eps sin(Omega t)) x = 0
    %     FloquetSystem.flapPeters(p, gamma, mu)      beta'' + C(t) beta' + K(t) beta = 0 (Peters' coefficients)
    %
    %   Methods:
    %     [PhiT, t, path] = monodromy()          monodromy matrix, time grid, Phi(t)(:)' on the grid
    %     [s, mu, V]      = exponents()          exponents (principal log), multipliers, eigenvectors
    %     tf              = isBubble()           true inside a resonance region (real multipliers)
    %     [q, t]          = periodicPart(k, i)   state i of the periodic part of mode k on [0, T)
    %     [phi, c]        = participation(nRange, k, i)   Peters' modal participation
    %     [m, omega, h]   = windingM(nPer)       addition factor from the rotation number (n = 2)
    %     [eta, Vh, H]    = hillEig(N)           Hill matrix eigenvalues/eigenvectors, harmonics -N..N
    %     [m, omega]      = hillM(N)             addition factor from the Hill eigenvectors
    %     ReHill          = hillRealParts(N)     real parts of the exponents from the Hill spectrum

    properties (SetAccess = private)
        A           % function handle A(t)
        T           % period
        Omega       % fundamental frequency 2*pi/T
        n           % number of states
        params      % struct with parameters
        opts        % options
    end

    properties (Access = private)
        PhiT_ = [];  t_ = [];  path_ = [];
        s_ = [];  mu_ = [];  V_ = [];
        hillN_ = [];  hillEta_ = [];  hillV_ = [];  hillH_ = [];
    end

    methods
        function obj = FloquetSystem(A, T, n, params, opts)
            if nargin < 4 || isempty(params), params = struct(); end
            if nargin < 5, opts = struct(); end
            obj.A      = A;
            obj.T      = T;
            obj.Omega  = 2*pi/T;
            obj.n      = n;
            obj.params = params;
            obj.opts   = FloquetSystem.defaultOpts(opts);
        end

        % -----------------------------------------------------------------
        function [PhiT, t, path] = monodromy(obj)
            % Integrate Phi' = A(t) Phi, Phi(0) = I over one period.
            % With opts.dense = true, Phi(t) is stored on nT equidistant points.
            if isempty(obj.PhiT_)
                n  = obj.n;
                o  = obj.opts;
                f  = @(t, x) reshape(obj.A(t) * reshape(x, n, n), n*n, 1);
                if o.dense
                    tspan = linspace(0, obj.T, o.nT);
                else
                    tspan = [0, obj.T];
                end
                odeOpts = odeset('RelTol', o.RelTol, 'AbsTol', o.AbsTol);
                [tt, X] = ode45(f, tspan, reshape(eye(n), n*n, 1), odeOpts);
                obj.PhiT_ = reshape(X(end, :), n, n);
                if o.dense
                    obj.t_    = tt(:);
                    obj.path_ = X;
                end
            end
            PhiT = obj.PhiT_;
            t    = obj.t_;
            path = obj.path_;
        end

        % -----------------------------------------------------------------
        function [s, mu, V] = exponents(obj)
            % Characteristic multipliers mu (eigenvalues of the monodromy
            % matrix), eigenvectors V and exponents s = log(mu)/T (principal
            % value of the logarithm), sorted by descending imaginary part.
            if isempty(obj.s_)
                [V, D] = eig(obj.monodromy());
                mu = diag(D);
                s  = log(mu) / obj.T;
                [~, idx] = sort(imag(s), 'descend');
                obj.s_  = s(idx);
                obj.mu_ = mu(idx);
                obj.V_  = V(:, idx);
            end
            s  = obj.s_;
            mu = obj.mu_;
            V  = obj.V_;
        end

        % -----------------------------------------------------------------
        function tf = isBubble(obj)
            % Inside a resonance region ("bubble") the multipliers are real.
            % For n = 2 this is detected by unequal real parts of the exponents.
            [s, mu] = obj.exponents();
            tol = obj.opts.tolBubble;
            if obj.n == 2
                tf = abs(real(s(1)) - real(s(2))) > tol;
            else
                tf = any(abs(imag(mu)) < tol * abs(mu));
            end
        end

        % -----------------------------------------------------------------
        function [q, t] = periodicPart(obj, k, stateIdx)
            % State stateIdx of the periodic part of mode k,
            % q(t) = e_i' * Phi(t) * v_k * exp(-s_k t), on the grid [0, T).
            if nargin < 2 || isempty(k), k = 1; end
            if nargin < 3 || isempty(stateIdx), stateIdx = 1; end
            [~, t, P] = obj.monodromy();
            if isempty(P)
                error('FloquetSystem:dense', 'periodicPart requires opts.dense = true.');
            end
            [s, ~, V] = obj.exponents();
            cols = stateIdx + obj.n * (0:obj.n-1);       % row stateIdx of Phi(t), column-major
            q = (P(:, cols) * V(:, k)) .* exp(-s(k) * t);
            q = q(1:end-1);                              % [0, T)
            t = t(1:end-1);
        end

        % -----------------------------------------------------------------
        function [phi, c] = participation(obj, nRange, k, stateIdx)
            % Peters' normalised modal participation of mode k: Fourier
            % coefficients c_n of the periodic part (harmonics nRange) and
            % phi_n = |c_n| / sum |c_n|.
            if nargin < 2 || isempty(nRange), nRange = -4:4; end
            if nargin < 3 || isempty(k), k = 1; end
            if nargin < 4 || isempty(stateIdx), stateIdx = 1; end
            q  = obj.periodicPart(k, stateIdx);
            M  = numel(q);
            C  = fft(q) / M;                             % C(n+1) belongs to exp(+i n Omega t)
            c  = C(mod(nRange, M) + 1).';
            mag = abs(c);
            if sum(mag) > 1e-12
                phi = mag / sum(mag);
            else
                phi = zeros(size(mag));
            end
        end

        % -----------------------------------------------------------------
        function [m, omega, h] = windingM(obj, nPer)
            % Addition factor (steps of 0.5) from the rotation number of
            % Phi(t)*v in the (x, x') plane over nPer periods, v renormalised
            % after each period. h = half-turns per period, omega = h*Omega/2.
            % Only for second-order scalar systems (n = 2).
            if obj.n ~= 2
                error('FloquetSystem:windingM', 'windingM is only defined for n = 2.');
            end
            if nargin < 2 || isempty(nPer), nPer = obj.opts.nPer; end
            [PhiT, ~, P] = obj.monodromy();
            if isempty(P)
                error('FloquetSystem:dense', 'windingM requires opts.dense = true.');
            end
            v   = [1; 0];
            tot = 0;
            for k = 1:nPer
                X   = P(:, 1:2) * v(1) + P(:, 3:4) * v(2);   % Phi(t)*v
                th  = unwrap(atan2(X(:, 2), X(:, 1)));
                tot = tot + (th(end) - th(1));
                v   = PhiT * v;
                v   = v / norm(v);
            end
            h     = abs(tot) / (nPer * pi);
            omega = h * obj.Omega / 2;
            if obj.isBubble()
                m = round(h) * 0.5;
            else
                m = floor(h + 1e-9) * 0.5;
            end
        end

        % -----------------------------------------------------------------
        function [eta, Vh, H] = hillEig(obj, N)
            % Hill matrix for x = exp(eta t) * sum_j c_j exp(i j Omega t),
            % j = -N..N:  (eta + i j Omega) c_j = sum_k A_{j-k} c_k.
            % The Fourier coefficients A_k are computed numerically from A(t),
            % so any system defined by A(t) can be used. Eigenvector layout:
            % blocks of n states ordered by harmonic j = -N..N.
            if nargin < 2 || isempty(N), N = obj.opts.NHill; end
            if isempty(obj.hillEta_) || obj.hillN_ ~= N
                n  = obj.n;
                Mf = obj.opts.nFourierA;
                tm = (0:Mf-1) * obj.T / Mf;
                Asamp = zeros(n, n, Mf);
                for i = 1:Mf
                    Asamp(:, :, i) = obj.A(tm(i));
                end
                Ak = fft(Asamp, [], 3) / Mf;             % Ak(:,:,k+1) belongs to exp(+i k Omega t)
                Ak(abs(Ak) < 1e-13) = 0;
                js  = -N:N;
                nb  = numel(js);
                H   = zeros(n*nb);
                for a = 1:nb
                    ra = (a-1)*n + (1:n);
                    for b = 1:nb
                        d = js(a) - js(b);
                        if abs(d) < Mf/2
                            blk = Ak(:, :, mod(d, Mf) + 1);
                            if a == b
                                blk = blk - 1i * js(a) * obj.Omega * eye(n);
                            end
                            H(ra, (b-1)*n + (1:n)) = blk;
                        end
                    end
                end
                [Vh, E] = eig(H);
                obj.hillN_   = N;
                obj.hillEta_ = diag(E);
                obj.hillV_   = Vh;
                obj.hillH_   = H;
            end
            eta = obj.hillEta_;
            Vh  = obj.hillV_;
            H   = obj.hillH_;
        end

        % -----------------------------------------------------------------
        function [m, omega, mAll] = hillM(obj, N, stateIdx)
            % Addition factor (steps of 0.5) from the Hill eigenvectors.
            % Each eigenvector is turned into the Floquet solution
            % z(t) = exp(i Im(eta) t) * sum_j c_j exp(i j Omega t) of state stateIdx.
            %   complex multipliers: winding of z over one period
            %   real multipliers   : zeros of the real solution on [0, T]
            % m = floor(2 omega/Omega)/2. All converged rungs of a ladder give
            % the same value; m is the most frequent |m| among the rungs with
            % |Im(eta)| <= opts.hillCentral * Omega.
            if nargin < 2 || isempty(N), N = obj.opts.NHill; end
            if nargin < 3 || isempty(stateIdx), stateIdx = 1; end
            [eta, Vh] = obj.hillEig(N);
            n     = obj.n;
            T     = obj.T;
            Om    = obj.Omega;
            js    = -N:N;
            nSamp = 64 * (2*N + 1);
            t     = linspace(0, T, nSamp + 1);
            E     = exp(1i * Om * js.' * t);
            omegaAll = zeros(numel(eta), 1);
            for i = 1:numel(eta)
                c  = Vh(stateIdx:n:end, i).';
                z  = exp(1i * imag(eta(i)) * t) .* (c * E);
                mu = exp(eta(i) * T);
                if abs(imag(mu)) < 1e-6 * abs(mu)
                    [~, kmax] = max(abs(z));
                    x  = real(z * exp(-1i * angle(z(kmax))));
                    sx = sign(x); sx(sx == 0) = 1;
                    omegaAll(i) = sum(sx(1:end-1) ~= sx(2:end)) * pi / T;
                else
                    th = unwrap(angle(z));
                    omegaAll(i) = (th(end) - th(1)) / T;
                end
            end
            mAll    = sign(omegaAll) .* floor(2*abs(omegaAll)/Om + 1e-6) / 2;
            central = abs(imag(eta)) <= obj.opts.hillCentral * Om;
            m       = mode(abs(mAll(central)));
            omega   = median(abs(omegaAll(central & abs(mAll) == m)));
        end

        % -----------------------------------------------------------------
        function ReHill = hillRealParts(obj, N)
            % Real parts of the n Floquet exponents from the Hill spectrum:
            % one rung per ladder (Im(eta) in (-Omega/2, Omega/2]) and, among
            % those, the n eigenvectors with the most centred harmonic content.
            if nargin < 2 || isempty(N), N = obj.opts.NHill; end
            [eta, Vh] = obj.hillEig(N);
            n      = obj.n;
            js     = -N:N;
            W      = zeros(numel(js), numel(eta));
            for a = 1:numel(js)
                W(a, :) = sum(abs(Vh((a-1)*n + (1:n), :)).^2, 1);
            end
            W      = W ./ sum(W, 1);
            spread = (abs(js) * W).';
            Om     = obj.Omega;
            cand   = find(imag(eta) > -Om/2 + 1e-6 & imag(eta) <= Om/2 + 1e-6);
            [~, order] = sort(spread(cand));
            ReHill = sort(real(eta(cand(order(1:n)))), 'descend');
        end
    end

    % =====================================================================
    methods (Static)
        function o = defaultOpts(o)
            % Default options; fields given in o override the defaults.
            if nargin < 1 || isempty(o), o = struct(); end
            d.RelTol      = 1e-10;   % ode45 relative tolerance
            d.AbsTol      = 1e-12;   % ode45 absolute tolerance
            d.dense       = true;    % store Phi(t) on an equidistant grid
            d.nT          = 2001;    % grid points per period (incl. both ends)
            d.nPer        = 50;      % periods for the rotation number
            d.tolBubble   = 1e-6;    % tolerance for unequal real parts
            d.NHill       = 15;      % Hill truncation order (harmonics -N..N)
            d.nFourierA   = 64;      % samples for the Fourier coefficients of A(t)
            d.hillCentral = 3;       % |Im(eta)| <= hillCentral*Omega counts as converged
            f = fieldnames(d);
            for i = 1:numel(f)
                if ~isfield(o, f{i}), o.(f{i}) = d.(f{i}); end
            end
        end

        function S = mathieuDamped(nu02, nuC2, D, Omega, opts)
            % phi'' + 2D phi' + (nu0^2 + nuC^2 cos(Omega t)) phi = 0
            if nargin < 4 || isempty(Omega), Omega = 1; end
            if nargin < 5, opts = struct(); end
            A = @(t) [0, 1; -(nu02 + nuC2*cos(Omega*t)), -2*D];
            p = struct('system', 'mathieuDamped', 'nu02', nu02, 'nuC2', nuC2, 'D', D, 'Omega', Omega);
            S = FloquetSystem(A, 2*pi/Omega, 2, p, opts);
        end

        function S = mathieuUndamped(w, epsVal, Omega, opts)
            % x'' + (w^2 + eps sin(Omega t)) x = 0   (Peters' form)
            if nargin < 3 || isempty(Omega), Omega = 1; end
            if nargin < 4, opts = struct(); end
            A = @(t) [0, 1; -(w^2 + epsVal*sin(Omega*t)), 0];
            p = struct('system', 'mathieuUndamped', 'w', w, 'eps', epsVal, 'Omega', Omega);
            S = FloquetSystem(A, 2*pi/Omega, 2, p, opts);
        end

        function S = flapPeters(pFlap, gamma, mu, opts)
            % beta'' + C(t) beta' + K(t) beta = 0, t = azimuth, T = 2*pi
            % C = gamma/8 (1 + 4mu/3 sin t), K = p^2 + gamma/8 (4mu/3 cos t + mu^2 sin 2t)
            if nargin < 4, opts = struct(); end
            C = @(t) gamma/8 * (1 + 4*mu/3*sin(t));
            K = @(t) pFlap^2 + gamma/8 * (4*mu/3*cos(t) + mu^2*sin(2*t));
            A = @(t) [0, 1; -K(t), -C(t)];
            p = struct('system', 'flapPeters', 'p', pFlap, 'gamma', gamma, 'mu', mu, 'Omega', 1);
            S = FloquetSystem(A, 2*pi, 2, p, opts);
        end
    end
end
