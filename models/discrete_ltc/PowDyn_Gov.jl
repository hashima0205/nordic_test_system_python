@mtkmodel Gov begin
  @structural_parameters begin
      P0_input	 =	 false
  end
  @variables begin
    x(t),		    [description = "",guess=0]
    x1(t),		  [description = "",guess=0]
    x2(t),		  [description = ""]
    # o1(t),		 [description = ""]
    o2(t),		 [description = ""]
    # o3(t),		 [description = ""]
    o4(t),		 [description = ""]
    o5(t),		 [description = ""]
    yi(t),		 [description = ""]
    yi1(t),		 [description = ""]
    yi2(t),		 [description = ""]
    # yi3(t),		 [description = ""]
    yi4(t),		 [description = ""]
    # z(t),		 [description = ""]
  end
  @parameters begin
    Sigma		=0.04, 	[description = " []"]
    if !P0_input
      P0
    end
  end
  @components begin
      xspeed	 =	 RealInput()
      pgt	 =	 RealInput()
      if P0_input
          P0	 =	 RealInput()
      end
      z_out	 =	 RealOutput()
      aint = Integrator_antiwindup(K=1,T=1,outMin=0,outMax=1)#,guess=0.490)
  end
  @equations begin
    o2		~	-xspeed.u+1

    Dt(x)		~	(pgt.u-x)/2
    o4		~	x

    if P0_input
      yi		~	-o4+P0.u
    else
      yi		~	-o4+P0
    end

    yi1		~	o2+yi*Sigma

    Dt(x1)		~	0.4*yi1
    o5		~	2*yi1+x1

    yi2		~	o5-z_out.u

    yi4		~	clamp(5*yi2,-0.1,0.1)

    aint.in ~ yi4
    z_out.u ~ aint.out
    # Dt(x2)		~	yi4
    # z_out.u		~	clamp(x2,0,1)

  end
end
