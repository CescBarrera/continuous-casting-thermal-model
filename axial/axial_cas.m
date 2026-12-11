function [red, full, ofs] = axial_cas(P, scheme, verbose)
%AXIAL_CAS  Resol un cas reduit i complet amb la mateixa malla i el mateix R(z).
%   1) casting_solver(P) dona R(z) (i T_motlle, que es dada) i la solucio reduida original;
%   2) red  = axial_solver(axial = 0, scheme): equacio reduida;
%      full = axial_solver(axial = 1, scheme): equacio completa;
%   tots dos amb els colzes de f_l(T) arrodonits P.smooth K (per defecte 0,05 K;
%   zona pastosa de 2 K) perque el Newton 2D convergeixi. Reduit i complet usen
%   exactament les mateixes propietats: nomes difereix el terme axial.
if nargin < 3, verbose = false; end
ofs = casting_solver(P);                        % sense arrodonir (referencia del document)
if ~isfield(P,'smooth'), P.smooth = 0.05; end
o = struct('scheme',scheme,'verbose',verbose);
o.axial = 0;  red  = axial_solver(P, ofs.R, ofs.T, o);
o.axial = 1;  full = axial_solver(P, ofs.R, red.T, o);
end
