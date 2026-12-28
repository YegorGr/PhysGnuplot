set encoding utf8
set terminal pngcairo size 1000,620 enhanced font 'Arial,12'
set grid ls 1 lc rgb '#cccccc' lw 1

set output 'results/png/T_vs_phi.png'
set title 'Зависимость периода от амплитуды (l = 26.0 см)'
set xlabel 'Амплитуда колебаний φ_x, град'
set ylabel 'Период колебаний T, с'
set key top left box
plot 'results/dat/data_T_phi.dat' using 1:2 with points pt 7 ps 0.7 lc rgb '#000000' title 'Эксперимент', \
     'results/dat/data_T_theory.dat' using 1:2 with lines lw 2 lc rgb '#d62728' title 'Теория (T_0 = 1.424 с, калибр.)', \
     'results/dat/data_T_theory.dat' using 1:3 with lines lw 2 lc rgb '#1f77b4' title 'Теория (T_{0,fit} = 1.334 с)', \
     'results/dat/data_T_theory.dat' using 1:4 with lines lw 1.8 dt 2 lc rgb '#2ca02c' title 'Приближение T_{0,fit}(1 + φ_x^2/16)', \
     'results/dat/data_T_theory.dat' using 1:5 with lines lw 1.5 dt 3 lc rgb '#777777' title 'Линейное приближение T_{0,fit}'

set output 'results/png/delta_T.png'
set title 'Отклонение экспериментального периода от теории (l = 26.0 см)'
set xlabel 'Амплитуда колебаний φ_x, град'
set ylabel 'ΔT, с'
set key bottom left box
plot 0 with lines lw 1 lc rgb '#000000' notitle, \
     'results/dat/data_T_phi.dat' using 1:3 with points pt 7 ps 0.7 lc rgb '#d62728' title 'T_{эксп} - T_{теор}(T_0)', \
     'results/dat/data_T_phi.dat' using 1:4 with points pt 7 ps 0.7 lc rgb '#1f77b4' title 'T_{эксп} - T_{теор}(T_{0,fit})'

set output 'results/png/damping_models.png'
set title 'Сравнение моделей трения (l = 26.0 см)'
set xlabel 'Средняя за полупериод угловая скорость <dφ/dt>, рад/с'
set ylabel 'Безразмерный параметр затухания'
set yrange [-0.005:0.12]
set key top right box
plot 'results/dat/data_damping.dat' using 1:2 with points pt 7 ps 0.7 lc rgb '#d62728' title 'α — сухое трение (не зависит от скорости)', \
     'results/dat/data_damping.dat' using 1:3 with points pt 7 ps 0.7 lc rgb '#2ca02c' title 'β — вязкое трение (линейное по скорости)', \
     'results/dat/data_damping.dat' using 1:4 with points pt 7 ps 0.7 lc rgb '#1e90ff' title 'γ — квадратичное трение'
unset yrange

set output 'results/png/phase_portrait.png'
set title 'Фазовый портрет нелинейного маятника с затуханием'
set xlabel 'Угол поворота φ, рад'
set ylabel 'Безразмерная угловая скорость dφ/dτ'
set key top right box
plot 'results/dat/data_phase_sep.dat' using 1:2 with lines lw 2 lc rgb '#d62728' title 'Сепаратриса (β = 0)', \
     'results/dat/data_phase_sep.dat' using 1:3 with lines lw 2 lc rgb '#d62728' notitle, \
     'results/dat/data_phase_traj.dat' using 1:2 with lines lw 1 lc rgb '#1f77b4' title 'Траектория (β = 0.0077)'

set output 'results/png/T0_vs_l.png'
set title 'Зависимость периода малых колебаний от положения груза'
set xlabel 'Положение груза l, см'
set ylabel 'Период линейных колебаний T_0, с'
set key top right box
plot 'results/dat/data_T0_l.dat' using 1:2:3 with yerrorlines pt 7 lw 2 lc rgb '#d62728' title 'T_0 (калибровка со 180°)', \
     'results/dat/data_T0_l.dat' using 1:4 with linespoints pt 5 lw 2 dt 2 lc rgb '#1f77b4' title 'T_{0,fit} (подгонка по кривой T(φ_x))'
