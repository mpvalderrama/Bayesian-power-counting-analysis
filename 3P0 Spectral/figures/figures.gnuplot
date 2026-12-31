set term postscript eps enhanced color dl 4 27
set size 1,1 

# The Physical Parameters:
M=2.0*469.46
hbc=197.33
Pi = 3.14159265

set nolabel
set output 'log-bayes.eps'

set xlabel "{/Symbol L} [MeV]" offset 0,-.5 font "Helvetica,30"
set ylabel "log(B_{MW/W})" offset -0.5,-0.3 font "Helvetica,30" 
set label "^3P_0" at 35,10 font "Helvetica,40"

plot 'log-MW-over-W.plot' u 1:2 t "A" w l lw 5 lt 1 lc 7 dt (3.5,0.4,0.2,0.4), 'log-MW-over-W.plot' u 1:3 t "B" w l lw 5 lt 2 lc 6 dt (1.5,1.0,1.5,1.0), 'log-MW-over-W.plot' u 1:4 t "C" w l lw 5 lt 3 lc 2 dt (0.5,0.4,0.5,0.4)
