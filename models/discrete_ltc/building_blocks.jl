

@mtkmodel Integrator_antiwindup begin
    @structural_parameters begin
        K = 1.0  # Gain
        T = 1.0  # Time constant
        guess = 0.0  # Initial guess for integrator state
        outMin = -Inf  # Minimum output limit
        outMax = Inf   # Maximum output limit
    end
    @variables begin
        in(t), [description="Input signal", input=true]
        out(t), [description="Output signal", output=true]
        internal(t), [description="Integrator state",guess=guess]
        internal_dt(t), [description="Derivative of integrator state"]
        u(t), [description="Integrator input"]
    end

    @equations begin
        u		~	ifelse(T>0, K*in/T, 0)

        internal_dt ~  ifelse(internal <= outMin,max(u, 0.0),        
                ifelse(internal >= outMax,min(u, 0.0),   u))
        Dt(internal) ~ internal_dt

        out		~	clamp(internal, outMin, outMax)

    end
end


@mtkmodel LeadLag begin
    @structural_parameters begin
        K = 1.0
        T1 = 1.0
        T2 = 1.0
        guess = 0.0
    end
    @variables begin
        in(t), [description="Input signal", input=true]
        out(t), [description="Output signal", output=true]
        internal(t), [description="Internal state", guess=guess]
    end
    @equations begin
        Dt(internal) ~ (in - internal) / T2
        out ~ K * (internal + (T1 / T2) * (in - internal))
    end
end
