
function result = ReheatRankineCycle(p1, p2, t3)

%% pump - isentropic compression

t1 = XSteam('Tsat_p', p1);
s1 = XSteam('sL_p' , p1);
h1 = XSteam('hL_p' , p1);
v1 = XSteam('vL_p' , p1);
wp = 100*v1*(p2-p1); % p in bar
h2 = h1 + abs(wp);
s2 = s1;

%% boiler - isobaric heat addition

p3 = p2;
h3 = XSteam('h_pT' , p3 , t3);
qin = h3 - h2;
s3 = XSteam('s_pT' , p3 , t3);
t2 = XSteam('T_ph', p2, h2);


%% turbine - isentropic expansion (including reheating)

p4 = (p3*p1)^0.5;
s4 = s3;
t4 = XSteam('T_ps' , p4 , s4);
h4 = XSteam('h_ps' , p4 , s4);
p5 = p4;
t5 = t3;
s5 = XSteam('s_pT' , p5 , t5);
h5 = XSteam('h_pT' , p5 , t5);

s6 = s5;
p6 = p1;
if  (XSteam('sV_p' , p6) < s6)
    t6 = XSteam('T_ps' , p6 , s6);
    h6 = XSteam('h_pT'  , p6 , t6);
else 
    x6 = (s6 - XSteam('sL_p' , p6))/(XSteam('sV_p' , p6) - XSteam('sL_p' , p6));
    t6 = XSteam('Tsat_p' , p6);
    h6 = XSteam('hL_p', p6) + x6 * (XSteam('hV_p', p6) - XSteam('hL_p', p6));
end

wt = (h3-h4)   + (h5-h6);
qrh = h5 - h4;
qin = qin + qrh;

%% condenser - isobaric heat rejection

qout = h6 - h1;

%% final

wnet = wt - wp;
eff = (wnet/qin)*100;

Table = table([1;2;3;4;5;6] ,[p1; p2; p3; p4; p5; p6], [t1; t2; t3; t4; t5 ;t6], [h1; h2; h3; h4; h5; h6], [s1; s2; s3; s4; s5; s6], ...
    'VariableNames', {'State' ,'Pressure_bar', 'Temperature_C', 'Enthalpy_kJkg', 'Entropy_kJkgK'});
disp('Reheating Rankine Cycle Results');
disp(Table)
fprintf('Net work done is %.2f kJ/kg\n', wnet)
fprintf('Efficiency of process is %.2f%%\n', eff)

%% T-s

subplot(2,2,1)
n = 10000;

s_1 = s1 * ones(1, n);
t_1 = linspace(t1, t2, n);
plot(s_1,t_1,'-b')
hold on

t_2a = linspace(t2,XSteam('Tsat_p', p2), n/3);
s_2a = linspace(s2,XSteam('sL_p', p2),n/3);
plot(s_2a,t_2a,'-b')
hold on

s_2b = linspace(XSteam('sL_p', p2),XSteam('sV_p', p2),n/3);
t_2b = XSteam('Tsat_p', p2) * ones(1,length(s_2b));
plot(s_2b,t_2b,'-b')
hold on 

t_2c = linspace(XSteam('Tsat_p' , p2),t3,n/3);
s_2c = zeros(1,length(t_2c));
for i = 1:length(t_2c)
    s_2c(i) = XSteam('s_pT' , p2 , t_2c(i));
end
plot(s_2c,t_2c,'-b')
hold on

t_n1 = linspace(t3,t4,n);
s_n1 = s3*ones(1,length(t_n1));
plot(s_n1,t_n1,'-b')
hold on

if s4 > XSteam('sV_p' , p4)
    t_n2 = linspace(t4,t5,n);
    s_n2 = [];
    for i = 1:length(t_n2)
        s_n2(i) = XSteam('s_pT', p4, t_n2(i));
    end
    plot(s_n2,t_n2,'-b')
    hold on
else
    x = (s4 - XSteam('sV_p' , p4))/(s4-s5);
    s_n2a = linspace(s4,XSteam('sV_p' , p4),x*n);
    t_n2a = t4*ones(1,length(s_n2a));
    plot(s_n2a,t_n2a,'-b')
    hold on
    t_n2b = linspace(t4,t5,n*(1-x));
    s_n2b = [];
    for i = 1:length(t_n2b)
        s_n2b(i) = XSteam('s_pT', p4, t_n2b(i));
    end
    plot(s_n2b,t_n2b,'-b')
    hold on

end



s_3 = s5 * ones(1, n);
t_3 = linspace(t3, XSteam('T_ps', p6, s5), n);
plot(s_3, t_3, '-b')
hold on

if s6 > XSteam('sV_p', p6)
    ratio = (s6 - XSteam('sV_p', p6)) / (s6 - XSteam('sL_p', p6));  
    ratio = max(0, min(1, ratio));
    n1 = round(n * ratio);  
    n2 = n - n1;
    t_4a = linspace(t6, XSteam('Tsat_p', p6), n1);
    s_4a = zeros(1,length(t_4a));
    
    for i = 1:length(t_4a)
        s_4a(i) = XSteam('s_pT', p6, t_4a(i));
    end
    plot(s_4a, t_4a, '-b'); hold on;

    s_4b = linspace(XSteam('sV_p', p6), XSteam('sL_p', p6), n2);
    t_4b = XSteam('Tsat_p', p6) * ones(1,length(s_4b));
    plot(s_4b, t_4b, '-b'); hold on;
else
   
    s_4 = linspace(XSteam('sL_p', p6), s6, n);
    t_4 = XSteam('Tsat_p', p6) * ones(1,length(s_4));
    plot(s_4, t_4, '-b');
end

xlabel("Specific Entropy")
ylabel("Temperature")
grid on
hold on





% saturation lines 

T = linspace(0.01, 373.95, 500); 
sL = zeros(1,length(T));
sV = zeros(1,length(T));
for i = 1:length(T)
    sL(i) = XSteam('sL_T', T(i));
    sV(i) = XSteam('sV_T', T(i));
end
plot(sL,T,'-r')
plot(sV,T,'-r')
hold on
h_blue = plot(NaN, NaN, '-b', 'LineWidth', 2);
h_red = plot(NaN, NaN, '-r', 'LineWidth', 2);
legend([h_blue, h_red], {'Rankine Cycle', 'Saturation Dome'}, 'Location', 'best');
title('T vs s')
hold off

%% h-s 

subplot(2,2,2)
n = 10000;

% Ensure s_4 is defined for h-s diagram
if ~exist('s_4', 'var')
    s_4 = linspace(XSteam('sV_p', p6), XSteam('sL_p', p6), n);
end

h_1 = linspace(h1,h2,n);
plot(s_1,h_1,'-b')
hold on

h_2a = zeros(1,length(s_2a));
for i = 1:length(s_2a)
    h_2a(i) = XSteam('h_ps', p2, s_2a(i));
end

h_2b = zeros(1,length(s_2b));
for i = 1:length(s_2b)
    h_2b(i) = XSteam('h_ps', p2, s_2b(i));
end

h_2c = zeros(1,length(s_2c));
for i = 1:length(s_2c)
    h_2c(i) = XSteam('h_ps', p2, s_2c(i));
end

s_2 = [s_2a, s_2b, s_2c];
h_2 = [h_2a, h_2b, h_2c];
plot(s_2, h_2, '-b');
hold on

h_34 = linspace(h3,h4,n);
s_34 = linspace(s3,s4,n);
plot(s_34, h_34, '-b')
hold on

h_45 = linspace(h4,h5,n);
s_45 = linspace(s4,s5,n);
plot(s_45, h_45, '-b')
hold on

h_56 = linspace(h5,h6,n);
s_56 = linspace(s5,s6,n);
plot(s_56, h_56, '-b')
hold on

h_61 = linspace(h6,h1,n);
s_61 = linspace(s6,s1,n);
plot(s_61, h_61, '-b')
hold on

% saturation lines
T = linspace(0.01, 373.95, 500);  
hL = zeros(1,length(T)); 
hV = zeros(1,length(T));
sL = zeros(1,length(T)); 
sV = zeros(1,length(T));

for i = 1:length(T)
    hL(i) = XSteam('hL_T', T(i));   
    hV(i) = XSteam('hV_T', T(i));   
    sL(i) = XSteam('sL_T', T(i));   
    sV(i) = XSteam('sV_T', T(i));   
end

plot(sL, hL, 'r'); 
hold on;   
plot(sV, hV, 'r');            
xlabel('Specific Entropy (kJ/kg·K)' );
ylabel('Specific Enthalpy (kJ/kg)');
title('h–s Diagram for Reheat Rankine Cycle')
grid on
h_blue = plot(NaN, NaN, '-b', 'LineWidth', 2);
h_red = plot(NaN, NaN, '-r', 'LineWidth', 2);
legend([h_blue, h_red], {'Rankine Cycle', 'Saturation Dome'}, 'Location', 'best');
hold off

%% p2 vs eff 

p2_range = 20:10:180;
eff_p2 = arrayfun(@(p2) rankine_eff(p1,p2,t3), p2_range);
subplot(2,2,3)
plot(p2_range,eff_p2)
title('Efficiency vs Boiler Pressure')
xlabel('Boiler Pressure')
ylabel('Efficiency')
grid on

%% p1 vs eff

p1_range = 0.05:0.05:0.5;
eff_p1 = arrayfun(@(p1) rankine_eff(p1,p2,t3), p1_range);
subplot(2,2,4)
plot(p1_range,eff_p1)
title('Efficiency vs Condenser Pressure')
xlabel('Condenser Pressure')
ylabel('Efficiency')
grid on

%% 

    result.eff = eff;
    result.wnet = wnet;
    result.Table = Table;