function eff = rankine_eff2(p1,p2,t3)

    % --- State 1 (condenser outlet)
    h1 = XSteam('hL_p', p1);
    s1 = XSteam('sL_p', p1);
    v1 = XSteam('vL_p', p1);

    % --- State 2 (after pump)
    h2 = h1 + v1 * (p2 - p1) * 100;    % kJ/kg
    s2 = XSteam('sL_p', p2);           % approx (since liquid is nearly incompressible)

    % --- State 3 (boiler outlet - superheated)
    h3 = XSteam('h_pT', p2, t3);
    s3 = XSteam('s_pT', p2, t3);

    % --- State 4 (after isentropic expansion)
    s4 = s3;
    h4 = XSteam('h_ps', p1, s4);

    % --- Work and heat
    wt = h3 - h4;
    wp = h2 - h1;
    qin = h3 - h2;

    % --- Efficiency
    eff = (wt - wp) / qin * 100;
end