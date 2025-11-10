c_hemite.o : 
c_iks.o : 
c_ops.o : c_var.o 
c_setup.o : e_Ef.o c_var.o 
c_var.o : 
e_Ef.o : 
i_berry_main.o : c_var.o e_Ef.o i_berry_vars.o 
i_berry_vars.o : c_var.o e_Ef.o 
i_print_qe.o : 
i_simple_main.o : i_simple_vars.o 
i_simple_oam.o : e_Ef.o i_simple_vars.o 
i_simple_spin.o : e_Ef.o i_simple_vars.o 
i_simple_vars.o : c_var.o e_Ef.o 
i_simple_vel.o : e_Ef.o i_simple_vars.o 
