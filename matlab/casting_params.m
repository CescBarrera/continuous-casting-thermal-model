function P = casting_params()
%CASTING_PARAMS  Parametres per defecte del model.
%   ATENCIO: son valors ORIENTATIUS (annex A del document), no dades de planta.
%   Canvia'ls aqui o sobreescriu-los: P = casting_params(); P.v = 0.04;

% --- geometria i operacio
P.R0   = 0.04;      % radi interior del motlle [m]
P.v    = 0.05;      % velocitat d'extraccio [m/s]
P.T0   = 1150;      % temperatura d'abocament [C]
P.Lmot = 0.8;       % longitud del motlle [m]
P.zend = 6.0;       % longitud total simulada [m]
% --- propietats del coure (orientatives)
P.rl = 8000;  P.rs = 8350;      % densitat liquid / solid [kg/m3]
P.kl = 165;   P.ks = 330;       % conductivitat [W/mK]
P.cp = 500;                     % calor especifica [J/kgK] (igual per a les dues fases)
P.Lf = 2.05e5;                  % calor latent [J/kg]
P.Tl = 1085;                    % liquidus [C]
P.dTreg = 2;                    % Tl - Ts [K]
% --- zona 1 (motlle, air gap)
P.hc   = 2000;      % conductancia de contacte [W/m2K]  (A CALIBRAR)
P.ka   = 0.07;      % conductivitat de l'aire [W/mK]
P.ecu  = 0.5;       % emissivitat del coure
P.emot = 0.8;       % emissivitat del motlle
P.Tmot = 200;       % temperatura de la paret del motlle [C] (constant)
P.gap  = 'full';    % 'full' = air gap del model; 'contact' = sense air gap (nomes h_c)
% --- zona 2 (esprais)
P.Lspr = 2.5;       % longitud de la zona amb esprai, a partir de Lmot [m]
P.W    = 10;        % densitat de flux d'aigua [L/(m2 s)]
P.A    = 1000;  P.n = 0.6;  P.B = 0.0075;   % Nozaki (A CALIBRAR; correlacio d'acer)
P.Tw   = 25;        % temperatura de l'aigua d'esprai [C]
P.Tamb = 30;        % temperatura de la nau [C]
P.hnat = 10;        % conveccio natural [W/m2K]
% --- malla
P.Nr = 100;   P.Nz = 1200;
% --- nomes per a proves (V1, V2): h gran => temperatura superficial fixa a P.Tw
P.hbig = [];
end
