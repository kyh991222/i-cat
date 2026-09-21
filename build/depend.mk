c_hemite.o : 
c_iks.o : 
c_setup.o : e_Ef.o 
e_Ef.o : 
i_berry_main.o : e_Ef.o i_berry_vars.o c_version.o 
i_berry_vars.o : e_Ef.o 
i_print_qe.o : c_version.o 
i_simple_main.o : i_simple_vars.o c_version.o 
i_simple_oam.o : e_Ef.o i_simple_vars.o 
i_simple_SLI.o : e_Ef.o i_simple_vars.o 
i_simple_spin.o : e_Ef.o i_simple_vars.o 
i_simple_vars.o : e_Ef.o 
i_simple_vel.o : e_Ef.o i_simple_vars.o 
