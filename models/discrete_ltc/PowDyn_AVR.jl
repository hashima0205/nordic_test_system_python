@mtkmodel AVR begin
  @structural_parameters begin
      V0_input	 =	 false
  end
  @variables begin
    x(t),		   [description = ""]
    # x1(t),		 [description = ""7  ]
    # x2(t),		 [description = ""
    x3(t),		 [description = "", guess=0.0]
    x4(t),		 [description = "", guess=0.0]
    x5(t),		 [description = "", guess=0.0]
    array_t(t),		 [description = ""]
    dx(t),		 [description = "" ]  
    dx1(t),		 [description = ""]   
    dx2(t),		 [description = "" ]  
    dx3(t),		 [description = ""]     
    o1(t),		 [description = ""]
    o2(t),		 [description = ""]
    o3(t),		 [description = ""]
    y(t),		 [description = ""]
    y1(t),		 [description = ""]
    y2(t),		 [description = ""]
    y3(t),		 [description = ""]
    yi(t),		 [description = ""]
    yi1(t),		 [description = ""]
    yi2(t),		 [description = ""]
    yi3(t),		 [description = ""]
    yi4(t),		 [description = ""]
    yi5(t),		 [description = ""]
    yi6(t),		 [description = ""]
    yi7(t),		 [description = ""]
    yi8(t),		 [description = ""]
     ve(t),		 [description = ""]
  end
  @parameters begin
    ifdlim		=1.8991, 	[description = " []"]
    Ta		=10.0, 	[description = " []"]
    Tb		=20.0, 	[description = " []", bounds=[0, Inf]]
    G		=70.0, 	[description = " []"]
    Kp		=75.0, 	[description = " []"]
    Tw		=15.0, 	[description = " []", bounds=[0, Inf]]
    T1		=0.2, 	[description = " []", bounds=[0, Inf]]
    T2		=0.01, 	[description = " []", bounds=[0, Inf]]
    PSS_act		=1.0, 	[description = " []"]
    C		=0.1, 	[description = " []"]
    L1		=-11.0, 	[description = " []"]
    L2		=4.0, 	[description = " []"]
    Vset_pf = 1.037, [description=""]
    V0 = 1.0, [description=""]
  end
  @components begin
      ie	 =	 RealInput()
      ut	 =	 RealInput()
      xspeed	 =	 RealInput()
       ve_out	 =	 RealOutput()
       int2 = Integrator_antiwindup(K=1,T=1,outMin=0,outMax=L2)
       int1 = Integrator_antiwindup(K=1,T=1,outMin=L1,outMax=999)
       ll = LeadLag(K=G,T1=Ta,T2=Tb)
  end
  @equations begin
    yi1		~	lookup_function(yi)
    #yi1 ~ yi
    yi8		~	clamp(yi5,-C,C)
    y1		~	-1*yi

    int2.in ~ yi4
    ve		~	int2.out

    yi4		~	10*yi3
    
    ll.in ~ yi2
    o2~ ll.out

    o3		~	ifelse(PSS_act==0,0,yi8)
    o1		~	ifdlim
    dx1		~	(Kp*xspeed.u-x3)/Tw
    Dt(x3)		~	dx1
    yi6		~	dx1
    dx2		~	(yi6-x4)/T1
    Dt(x4)		~	dx2
    yi7		~	x4+T1*dx2
    dx3		~	(yi7-x5)/T2
    Dt(x5)		~	dx3
    yi5		~	x5+T1*dx3
    yi		~	ie.u-o1
    y3		~	-ut.u+o3+V0

    yi3		~	o2-ve    
    y2		~	ifelse(y<0,y3,y1)

    int1.in ~ yi1
    y ~ int1.out

    yi2		~	min(y2,y3)
     ve_out.u		~	 ve
  end
end

"""
    FEX_function(u)

Rectifier commutation function FEX=f(IN) for excitation systems.
Port of OpenIPSL.NonElectrical.Nonlinear.FEX

This function models the voltage drop across a rectifier as a function
of the normalized current IN = K_C * I_fd / V_ex.
"""
function lookup_function(u)
    if u < -0.1
        return -1.0
    elseif u >= -0.1 && u < 0
        return 0
    elseif u >= 0
        return min(u,99)
    end
end
#=
lookup_function uses if/else statements. We need to register it as a symbolic function
to block MTK from tracing the function and handle it as a black box.
=#
Symbolics.@register_symbolic lookup_function(u)