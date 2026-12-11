function out = axial_solver(P, R, Tg, opt)
%AXIAL_SOLVER  Equacio completa (amb conduccio axial) resolta de cop en 2D.
%
%   rho v dh/dz = (1/r) d/dr(k r dT/dr) + d/dz(k dT/dz)
%
%   Mateixa discretitzacio que casting_solver.m (volums finits en eta = r/R(z),
%   entalpia, mateixes propietats, zona pastosa i contorns), pero:
%     - R(z) es FIXA (vector R, normalment el de casting_solver);
%     - totes les files z es resolen alhora: Newton amb jacobia esparsa,
%       calculat per diferencies finites amb coloracio (12 colors);
%     - terme axial en forma conservativa en coordenades (eta,z), incloent-hi
%       els termes creuats deguts a R'(z) (g = R'/R):
%         div(k grad T) = 1/(R^2 eta) { d_eta[ R^2 eta k ((1/R^2+eta^2 g^2) T_eta - eta g T_z) ]
%                                     + d_z [ R^2 eta k (T_z - eta g T_eta) ] }
%       El primer tros (1/R^2) T_eta es exactament el terme radial del reduit.
%   Contorns: T(eta,0) = opt.Tin (per defecte T0); flux axial nul a z = zend
%   (node fantasma mirall); simetria a l'eix; superficie: q(T) de casting_solver.
%
%   opt.axial  : factor del terme axial (0 = equacio reduida, 1 = completa)
%   opt.scheme : 'be'   -> Euler implicit en z (identic a casting_solver si axial = 0)
%                'bdf2' -> diferencies enrere de 2n ordre (menys difusio numerica)
%   opt.Tin    : perfil d'entrada (Nr+1 x 1)
%   opt.tol    : tolerancia de Newton en max|dT| [K]
%
%   Tg: estimacio inicial (Nr+1 x Nz+1). Sortida com casting_solver: out.T, out.z,
%   out.R, out.q, out.eta, out.P, i a mes out.it, out.dTlast.

if nargin < 4, opt = struct(); end
if ~isfield(opt,'axial'),  opt.axial  = 1;     end
if ~isfield(opt,'scheme'), opt.scheme = 'be';  end
if ~isfield(opt,'tol'),    opt.tol    = 1e-4;  end   % h(T) te colzes: Newton s'alenteix per sota
if ~isfield(opt,'maxit'),  opt.maxit  = 80;    end   % per etapa de continuacio (el tancament
                                                      % del pou a l'eix avanca ~1 cel.la cada poques iteracions)
if ~isfield(opt,'var'),    opt.var    = 'T';   end
if ~isfield(opt,'tolstall'),opt.tolstall = 0.02; end  % [K], vegeu newton()
if ~isfield(opt,'ncont'),  opt.ncont  = 1;     end   % nombre inicial de passos de continuacio
if ~isfield(opt,'verbose'),opt.verbose= false; end
N = P.Nr;  M = P.Nz;  de = 1/N;  dz = P.zend/M;
eta  = (0:N)'*de;
etaf = ((0:N-1)'+0.5)*de;
if ~isfield(opt,'Tin') || isempty(opt.Tin), opt.Tin = P.T0*ones(N+1,1); end
z  = (0:M)*dz;                       % fila
Rr = R(:)';                          % fila, M+1
V  = [de^2/8; eta(2:N)*de; de/2*(1-de/4)];          % volums (mesura eta d eta)
bdf2 = strcmpi(opt.scheme,'bdf2');

% --- geometria derivada de R(z)
Rp = zeros(1,M+1);                   % R' usat a l'adveccio (mateix esquema que h)
Rp(2:end) = (Rr(2:end)-Rr(1:end-1))/dz;
if bdf2, Rp(3:end) = (3*Rr(3:end)-4*Rr(2:end-1)+Rr(1:end-2))/(2*dz); end
a  = -eta*(Rp./Rr);                  % deriva (eta mobil), com a casting_solver
Rf = 0.5*(Rr(1:end-1)+Rr(2:end));    % R a les cares z (M)
gf = (Rr(2:end)-Rr(1:end-1))./(dz*Rf);              % g = R'/R a les cares z
gn = zeros(1,M+1);                   % g als nodes
gn(2:M) = (Rr(3:end)-Rr(1:end-2))./(2*dz*Rr(2:M));
gn(1) = (Rr(2)-Rr(1))/(dz*Rr(1));  gn(M+1) = (Rr(M+1)-Rr(M))/(dz*Rr(M+1));

% --- Newton
T = Tg;  n = (N+1)*(M+1);
[II,JJ] = ndgrid(1:N+1,1:M+1);
color = mod(II-1,3) + 3*mod(JJ-1,4) + 1;
[DI,DJ] = ndgrid(-1:1,-1:2);  DI = DI(:);  DJ = DJ(:);
% Incognita de Newton: opt.var = 'T' (temperatura) o 'h' (entalpia, T = T(h)).
% La solucio discreta es la mateixa; nomes canvia la convergencia.
% Continuacio adaptativa en el factor axial s: 0 -> opt.axial (passos que es
% doblen si convergeixen i es divideixen per 2 si no). Cal quan el terme axial
% es gran (v petita) o quan moltes cel.les son a la zona pastosa (colzes de h(T)).
useH = strcmpi(opt.var,'h');
if useH && isfield(P,'smooth') && P.smooth > 0
    error('axial_solver: var = ''h'' no es compatible amb P.smooth > 0 (T_of_h es la inversa sense arrodonir)');
end
if useH, U = hT(T); delFD = 1e-4*P.cp; else, U = T; delFD = 1e-4; end
dTfinal = NaN;  axf = 0;  axres = 0;  ds = opt.axial/opt.ncont;  ntot = 0;  conv = true;  dT = 0;  res = 0;
if opt.axial == 0, ds = 0; end
first = true;
while first || axf < opt.axial - 1e-12
    if first, s = axf + ds; first = false; else, s = min(axf + ds, opt.axial); end
    [Un, ok, it, dT, res] = newton(U, s);
    ntot = ntot + it;
    if ok, dTfinal = dT; end
    if ok
        U = Un;  axf = s;  ds = min(2*ds, opt.axial - axf);
        if opt.verbose, fprintf('   factor axial %.4f convergit (%d it.)\n', axf, it); end
    else
        ds = ds/2;
        if opt.verbose, fprintf('   factor axial %.4f NO convergit -> pas %.4g\n', s, ds); end
        if ds < opt.axial/512, conv = false; break; end
    end
    if ds <= 0, break; end
end
T = Umap(U);
if ~conv
    warning('axial_solver: no ha convergit (factor axial assolit %.4f, max|dT| = %.2e K)', axf, dT);
end
it = ntot;
out.res = res;  out.conv = conv;  out.axf = axf;  out.dTfinal = dTfinal;
if isfield(opt,'debug') && opt.debug          % per a proves: jacobia i residu al punt inicial
    axres = opt.axial;  U0 = U;  if useH, U0 = hT(Tg); else, U0 = Tg; end
    out.U0 = U0;  out.F0 = resid(Tg);  out.J0 = jacob(U0,out.F0);
    out.resid = @resid;  out.Umap = @Umap;
end
out.T = T;  out.z = z';  out.R = R(:);  out.eta = eta;  out.P = P;
q = qextv(P, T(end,:), Rr, z);  q(1) = NaN;  out.q = q';
out.it = it;  out.dTlast = dT;  out.opt = opt;

% =====================================================================
    function [U, ok, it, dT, res] = newton(U, s)
        axres = s;  ok = false;  dT = inf;  res = inf;  nst = 0;
        T = Umap(U);  F = resid(T);
        for it = 1:opt.maxit
            J  = jacob(U,F);
            d  = reshape(-(J\F(:)), N+1, M+1);
            dg = full(diag(J));  s0 = norm(F(:)./dg);
            Tf = Umap(U + d);
            [dT,imx] = max(abs(Tf(:) - T(:)));    % canvi de T amb el pas COMPLET [K]
            w = 1;
            for ls = 1:12                         % cerca lineal (norma 2 del residu escalat)
                Ut = U + w*d;  Tt = Umap(Ut);  F2 = resid(Tt);
                if norm(F2(:)./dg) < s0 || s0 < 1e-12, break; end
                w = w/2;
            end
            U = Ut;  T = Tt;  F = F2;
            res = max(abs(F2(:)./dg));
            if opt.verbose
                [ii,jj] = ind2sub([N+1 M+1], imx);
                fprintf('    it %2d: max|dT| (pas complet) = %.2e K a (i=%d, j=%d, T=%.3f)  w = %.3g\n', ...
                        it, dT, ii, jj, T(imx), w);
            end
            if dT < opt.tol, ok = true; return; end
            % Estancament per colzes de h(T): hi ha nodes just a Ts o Tl (p. ex. l'eix
            % a T = Tl al llarg del pou) i Newton hi cicla amb passos petits. S'accepta
            % si el pas complet ja es < opt.tolstall (precisio registrada a out.dTfinal).
            if it >= 4 && w < 1/8 && dT < opt.tolstall, ok = true; return; end
            if w < 1/64, nst = nst + 1; else, nst = 0; end
            if nst >= 4, return; end              % estancat lluny: que la continuacio redueixi el pas
        end
    end

    function T = Umap(U)
        if useH, T = T_of_h(U,P); else, T = U; end
    end

    function h = hT(T)
        [~,~,h] = props(T,P);
    end

    function F = resid(T)
        [rho,k,h] = props(T,P);
        % adveccio rho v dh/dz (a r fix) = rho v (dh/dz|eta + a dh/deta)
        dh = zeros(N+1,M+1);
        dh(:,2:end) = (h(:,2:end)-h(:,1:end-1))/dz;
        if bdf2, dh(:,3:end) = (3*h(:,3:end)-4*h(:,2:end-1)+h(:,1:end-2))/(2*dz); end
        adv = zeros(N+1,M+1);
        adv(2:end,:) = a(2:end,:).*(h(2:end,:)-h(1:end-1,:))/de;   % upwind
        LHS = rho*P.v.*(dh+adv);
        % radial (identic a casting_solver)
        kb = 0.5*(k(2:end,:)+k(1:end-1,:));
        fl = etaf.*kb.*(T(2:end,:)-T(1:end-1,:))/de;               % cares i+1/2
        q  = qextv(P, T(end,:), Rr, z);
        D = zeros(N+1,M+1);
        D(1,:)     = fl(1,:)/V(1);
        D(2:N,:)   = (fl(2:N,:)-fl(1:N-1,:))./V(2:N);
        D(N+1,:)   = (-Rr.*q - fl(N,:))/V(N+1);
        D = D./Rr.^2;
        % axial
        A = zeros(N+1,M+1);
        if axres ~= 0
            Te = zeros(N+1,M+1);                                  % dT/deta als nodes
            Te(2:N,:) = (T(3:end,:)-T(1:N-1,:))/(2*de);
            Te(N+1,:) = (T(N+1,:)-T(N,:))/de;
            Tz  = (T(:,2:end)-T(:,1:end-1))/dz;                   % cares z
            kz  = 0.5*(k(:,2:end)+k(:,1:end-1));
            Tef = 0.5*(Te(:,2:end)+Te(:,1:end-1));
            Phi = Rf.^2.*kz.*(Tz - eta.*gf.*Tef);                 % R^2 k (T_z - eta g T_eta)
            Ax = zeros(N+1,M+1);
            Ax(:,2:M)  = (Phi(:,2:M)-Phi(:,1:M-1))/dz;
            Ax(:,M+1)  = -2*Phi(:,M)/dz;                          % flux axial nul a zend
            Ax = Ax./Rr.^2;
            % termes creuats a les cares eta (nuls si R constant)
            Tzn = zeros(N+1,M+1);
            Tzn(:,2:M) = (T(:,3:end)-T(:,1:M-1))/(2*dz);
            Tzn(:,1)   = (T(:,2)-T(:,1))/dz;  Tzn(:,M+1) = (T(:,M+1)-T(:,M))/dz;
            Tzf = 0.5*(Tzn(2:end,:)+Tzn(1:end-1,:));
            G = etaf.*kb.*(etaf.^2.*gn.^2.*(T(2:end,:)-T(1:end-1,:))/de - etaf.*gn.*Tzf);
            Ac = zeros(N+1,M+1);
            Ac(1,:)   = G(1,:)/V(1);
            Ac(2:N,:) = (G(2:N,:)-G(1:N-1,:))./V(2:N);
            Ac(N+1,:) = -G(N,:)/V(N+1);   % a eta = 1 el flux total ve donat per q
            A = axres*(Ax + Ac);
        end
        F = LHS - D - A;
        F(:,1) = T(:,1) - opt.Tin;                                % entrada
    end

    function J = jacob(U,F0)
        del = delFD;                             % 1e-4 K, o 1e-4 cp J/kg si U = h
        rr = cell(12,1);  cc = rr;  vv = rr;
        for c = 1:12
            msk = (color == c);
            dF = (resid(Umap(U + del*msk)) - F0)/del;
            [ic,jc] = find(msk);
            ri = []; ci = []; vi = [];
            for m = 1:numel(DI)
                i2 = ic + DI(m);  j2 = jc + DJ(m);
                ok = i2 >= 1 & i2 <= N+1 & j2 >= 1 & j2 <= M+1;
                row = i2(ok) + (j2(ok)-1)*(N+1);
                col = ic(ok) + (jc(ok)-1)*(N+1);
                ri = [ri; row]; ci = [ci; col]; vi = [vi; dF(row)]; %#ok<AGROW>
            end
            rr{c} = ri;  cc{c} = ci;  vv{c} = vi;
        end
        J = sparse(vertcat(rr{:}), vertcat(cc{:}), vertcat(vv{:}), n, n);
    end
end

% =====================================================================
function [rho,k,h] = props(T,P)
Ts = P.Tl - P.dTreg;
x  = (T-Ts)/(P.Tl-Ts);
fl = min(max(x,0),1);
if isfield(P,'smooth') && P.smooth > 0
    % colzes de fl(x) a x = 0 i x = 1 arrodonits (C1) en +-e, e = smooth/dTreg.
    % Conserva fl(0+e..1-e) i la calor latent total; nomes canvia fl a +-smooth K de Ts i Tl.
    e = P.smooth/P.dTreg;
    m = abs(x) < e;      fl(m) = (x(m)+e).^2/(4*e);
    m = abs(x-1) < e;    fl(m) = 1 - (1+e-x(m)).^2/(4*e);
end
rho = fl*P.rl + (1-fl)*P.rs;
k   = fl*P.kl + (1-fl)*P.ks;
gl  = P.rl*fl./rho;
h   = P.cp*(T-Ts) + gl*P.Lf;
end

function T = T_of_h(h,P)
% inversa exacta de h(T) de props (h = cp (T-Ts) + gl Lf, gl = rl fl / rho)
Ts = P.Tl - P.dTreg;  a = P.cp*P.dTreg;  hl = a + P.Lf;
T = Ts + h/P.cp;                                  % solid (h <= 0)
m = h >= hl;  T(m) = P.Tl + (h(m)-hl)/P.cp;       % liquid
m = h > 0 & h < hl;
if any(m(:))
    hm = h(m);  d = P.rl - P.rs;
    % a d fl^2 + (a rs + Lf rl - h d) fl - h rs = 0
    A2 = a*d;  B = a*P.rs + P.Lf*P.rl - hm*d;  C = -hm*P.rs;
    if abs(d) < 1e-12
        fl = -C./B;
    else
        disc = sqrt(max(B.^2 - 4*A2.*C, 0));
        fl = (2*(-C))./(B + disc);                % arrel estable (B > 0)
    end
    T(m) = Ts + fl*P.dTreg;
end
end

function q = qextv(P,T,R,z)
% vectoritzat (files): identic a qext de casting_solver
sig = 5.670e-8;  TK = T + 273.15;
if ~isempty(P.hbig), q = P.hbig*(T-P.Tw); return; end
if strcmp(P.gap,'contact'), Rg = P.R0*ones(size(R)); else, Rg = R; end
Rl = max(log(P.R0./Rg),1e-12);
hg = 1./(1/P.hc + Rg.*Rl/P.ka);
Xi = 1/P.ecu + (1-P.emot)/P.emot*Rg/P.R0;
q1 = hg.*(T-P.Tmot) + sig*(TK.^4-(P.Tmot+273.15)^4)./Xi;
Wz = P.W*(z <= P.Lmot + P.Lspr);
hs = P.A*Wz.^P.n*(1-P.B*P.Tw);
q2 = hs.*(T-P.Tw) + P.ecu*sig*(TK.^4-(P.Tamb+273.15)^4) + P.hnat*(T-P.Tamb);
q = q2;  m1 = z <= P.Lmot;  q(m1) = q1(m1);
end
