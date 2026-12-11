%RUN_AXIAL  Executa la verificacio i la comparacio (efecte de la conduccio axial).
%   matlab -batch "run_axial"   (des de la carpeta axial/)
%   Sortides: sortida_verificacio.txt, sortida_comparacio.txt, resultats_comparacio.mat
%   Temps aproximat (portatil, R2026a): verificacio ~25 min, comparacio ~20 min.
run_axial_verificacio;
run_axial_comparacio;
