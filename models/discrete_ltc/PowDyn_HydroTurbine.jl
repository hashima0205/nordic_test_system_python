@mtkmodel HydroTurbine begin
  @structural_parameters begin
      z_input	 =	 false
  end
  @variables begin
    x(t),		 [description = "",guess=1]
    o1(t),		 [description = ""]
    # o2(t),		 [description = ""]
    o3(t),		 [description = ""]
    yi(t),		 [description = ""]
    # yi1(t),		 [description = ""]
    # pt(t),		 [description = ""]
  end
  @parameters begin
    Tw		=1.0, 	[description = " []"]
    if !z_input
      z
    end
  end
  @components begin
      if z_input
          z	 =	 RealInput()
      end
      pt_out	 =	 RealOutput()
  end
  @equations begin
    yi		~	-o1+1
    if z_input
      o1		~	ifelse((z.u>0.01),(o3/z.u)^2,1)
    else
      o1    ~ ifelse((z>0.01),(o3/z)^2,1)
    end

    Dt(x)		~	yi/Tw
    o3		~	x

    pt_out.u		~	o3*o1

  end
end
