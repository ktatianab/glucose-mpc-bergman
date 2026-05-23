clear all
close all
clc
import casadi.*

%Parametros del MPC
T = 5;        % tiempo de muestreo, 5 min
N = 12;       % horizonte: 12 pasos => 60 min


%Estos parámetros definen la dinámica del sistema.

p1 = 0.01; % tendencia natural de la glucosa a volver a su valor basal.
p2 = 0.015; % decaimiento de la acción de insulina.
p3 = 2e-6; % efecto de la insulina sobre la acción remota X.
p4 = 0.2; % eliminación de insulina.

Gb = 80; %glucosa basal.
Ib = 7; % insulina basal.

%Variables de estado
G = SX.sym('G'); %Glucosa
X = SX.sym('X'); %Insulina en los tejidos
I = SX.sym('I'); %Insulina plasmatica

states = [G; X; I];
n_states = length(states);

%Variable de control
u = SX.sym('u');  %Insulina inyectada por el controlador
controls = u;
n_controls = 1;

%Perturbación por comida
D = SX.sym('D');

%Modelo dinámico de ecuaciones diferenciales

rhs = [
    -p1*(G-Gb) - X*G + D;
    -p2*X + p3*(I-Ib);
    -p4*(I-Ib) + u
];

%Función del modelo
%dada una condición [G; X; I], una insulina u y una comida D, 
%calcula las derivadas del sistema.
f = Function('f',{states,controls,D},{rhs});


%VAriables de optimización
U = SX.sym('U',n_controls,N); %Secuencia futura de controles
Xvar = SX.sym('Xvar',n_states,N+1); %Trayectoria futura de estados

% P contiene estado inicial + referencias y perturbaciones
% por cada paso: [Gref; D]
P = SX.sym('P', n_states + N*2);

obj = 0;
g = [];

%Función de costo
qG = 1; %Penaliza el error de glucosa
qX = 0;
qI = 0;
qU = 0.01;

Q = diag([qG qX qI]);
R = qU;

% condición inicial
st = Xvar(:,1);
g = [g; st - P(1:3)];

%Construccion del problema
for k = 1:N
    st = Xvar(:,k);
    con = U(:,k);

    Gref = P(3 + 2*k - 1);
    Dk   = P(3 + 2*k);

    xref = [Gref; 0; Ib];

    %Costo acumulado
    obj = obj + (st - xref)'*Q*(st - xref) + con'*R*con;

    st_next = Xvar(:,k+1);

    f_value = f(st, con, Dk);
    st_next_euler = st + T*f_value;

    g = [g; st_next - st_next_euler];
end

%Variables finales de optimizacion
OPT_variables = [reshape(Xvar,3*(N+1),1); reshape(U,N,1)];

%Definición del problema no lineal
nlp_prob = struct('f', obj, 'x', OPT_variables, 'g', g, 'p', P);

opts = struct;
opts.ipopt.max_iter = 2000;
opts.ipopt.print_level = 0;
opts.print_time = 0;
opts.ipopt.acceptable_tol = 1e-8;
opts.ipopt.acceptable_obj_change_tol = 1e-6;

solver = nlpsol('solver','ipopt',nlp_prob,opts);



%Se definen  restricciones

args = struct;

% restricciones de igualdad: dinámica e inicial
args.lbg(1:3*(N+1)) = 0;
args.ubg(1:3*(N+1)) = 0;

% límites de G
args.lbx(1:3:3*(N+1),1) = 70;
args.ubx(1:3:3*(N+1),1) = 180;

% límites de X
args.lbx(2:3:3*(N+1),1) = 0;
args.ubx(2:3:3*(N+1),1) = inf;

% límites de I
args.lbx(3:3:3*(N+1),1) = 0;
args.ubx(3:3:3*(N+1),1) = inf;

% límites de u
u_min = 0;
u_max = 5;

args.lbx(3*(N+1)+1:3*(N+1)+N,1) = u_min;
args.ubx(3*(N+1)+1:3*(N+1)+N,1) = u_max;

%%Inicio de la simulacion


%  ESCENARIO 1 – Prueba con perturbación por comida
%  Condición inicial: G0 = 80 mg/dL, valor basal del modelo.
%  Referencia de glucosa: Gref = 100 mg/dL.
%  Se introduce una perturbación de comida entre 60 y 120 min mediante D = 2.
%  El MPC debe regular la glucosa hacia la referencia y mantenerla dentro
%  del rango seguro: 70 <= G <= 180 mg/dL.

t0 = 0;

x0 = [80; 0; 7];   % [G; X; I]

Gref = 100;

xx(:,1) = x0;
t(1) = t0;

u0 = zeros(N,1);
X0 = repmat(x0,1,N+1)';

sim_tim = 300;   % minutos
mpciter = 0;

u_cl = [];
xx1 = [];

%Bucle principal del mpc
while mpciter < sim_tim/T

    current_time = mpciter*T;

    args.p(1:3) = x0;

    for k = 1:N
        t_predict = current_time + (k-1)*T;

        % referencia de glucosa
        args.p(3 + 2*k - 1) = Gref;

        % perturbación por comida
        if t_predict >= 60 && t_predict <= 120
            Dk = 2.0;
        else
            Dk = 0;
        end

        args.p(3 + 2*k) = Dk;
    end

    args.x0 = [reshape(X0',3*(N+1),1); reshape(u0',N,1)];

    sol = solver('x0', args.x0, ...
                 'lbx', args.lbx, 'ubx', args.ubx, ...
                 'lbg', args.lbg, 'ubg', args.ubg, ...
                 'p', args.p);

    u_opt = full(sol.x(3*(N+1)+1:end));
    u_applied = u_opt(1);

    u_cl = [u_cl; u_applied];

    % simular un paso real
    D_real = meal_disturbance(current_time);

    f_value = full(f(x0, u_applied, D_real));
    x0 = x0 + T*f_value;

    t0 = t0 + T;

    xx(:,mpciter+2) = x0;

    % trayectoria predicha
    Xsol = reshape(full(sol.x(1:3*(N+1)))',3,N+1)';
    xx1(:,:,mpciter+1) = Xsol;

    % warm start
    X0 = [Xsol(2:end,:); Xsol(end,:)];
    u0 = [u_opt(2:end); u_opt(end)];

    mpciter = mpciter + 1;
end

%  ESCENARIO 2 – Prueba de hipoglucemia
%  Condición inicial: G0 = 60 mg/dL, por debajo del límite seguro de 70 mg/dL.
%  No se considera perturbación de comida: D = 0.
%  Como el controlador solo puede administrar insulina, la acción esperada
%  es reducir u hasta su límite inferior u_min = 0.
%  La recuperación de G ocurre por la dinámica natural del modelo hacia Gb,
%  no por una acción correctiva activa como carbohidratos o glucagón.
%  Se verifica que la glucosa no siga disminuyendo y que tienda a salir
%  de la zona de hipoglucemia.

x0_hypo  = [60; 0; 7];   % G inicial hipoglucémica
Gref_hypo = 100;          % misma referencia

xx_hypo        = zeros(3, sim_tim/T + 1);
xx_hypo(:,1)   = x0_hypo;
u_cl_hypo      = zeros(sim_tim/T, 1);

x0h  = x0_hypo;
u0h  = zeros(N,1);
X0h  = repmat(x0_hypo, 1, N+1)';

for mpciter_h = 0 : sim_tim/T - 1

    current_time_h = mpciter_h * T;

    % Parámetros: estado actual + referencia sin comida
    args.p(1:3) = x0h;
    for k = 1:N
        args.p(3 + 2*k - 1) = Gref_hypo;   % referencia glucosa
        args.p(3 + 2*k)     = 0;            % D=0, sin comida
    end

    args.x0 = [reshape(X0h', 3*(N+1), 1); reshape(u0h', N, 1)];

    sol_h = solver('x0', args.x0, ...
                   'lbx', args.lbx, 'ubx', args.ubx, ...
                   'lbg', args.lbg, 'ubg', args.ubg, ...
                   'p',   args.p);

    u_opt_h   = full(sol_h.x(3*(N+1)+1:end));
    u_app_h   = u_opt_h(1);

    u_cl_hypo(mpciter_h+1) = u_app_h;

    % Simulación real (sin comida)
    f_val_h = full(f(x0h, u_app_h, 0));
    x0h = x0h + T * f_val_h;

    xx_hypo(:, mpciter_h+2) = x0h;

    % Warm start
    Xsol_h = reshape(full(sol_h.x(1:3*(N+1)))', 3, N+1)';
    X0h = [Xsol_h(2:end,:); Xsol_h(end,:)];
    u0h = [u_opt_h(2:end); u_opt_h(end)];
end


function D = meal_disturbance(t)
    if t >= 60 && t <= 120
        D = 2.0;
    else
        D = 0;
    end
end


t_states = 0:T:sim_tim;       % eje de tiempo para estados (N+1 puntos)
t_control = 0:T:sim_tim-T;   % eje de tiempo para control  (N   puntos)



% ── Figura: Panel resumen Hiperglucemia (todos los estados + control) ─────────────────
figure('Name', 'Panel MPC – Páncreas Artificial', ...
       'Position', [100 100 900 700]);

subplot(4,1,1);
plot(t_states, xx(1,:), 'b', 'LineWidth', 1.8); hold on;
yline(Gref, '--k', 'LineWidth', 1.2);
yline(180,  '--r', 'LineWidth', 1);
yline(70,   '--m', 'LineWidth', 1);
patch([60 120 120 60],[60 60 190 190],[1 0.9 0.7],'FaceAlpha',0.2,'EdgeColor','none');
ylabel('G [mg/dL]'); title('Glucosa en sangre'); grid on; ylim([60 190]);
legend('G(t)','Ref','180','70','Comida','Location','best','FontSize',7);

subplot(4,1,2);
plot(t_states, xx(2,:), 'r', 'LineWidth', 1.8);
ylabel('X [min^{-1}]'); title('Acción remota de insulina (X)'); grid on;

subplot(4,1,3);
plot(t_states, xx(3,:), 'm', 'LineWidth', 1.8); hold on;
yline(Ib, '--k', 'LineWidth', 1.2);
ylabel('I [mU/L]'); title('Insulina plasmática (I)'); grid on;
legend('I(t)', 'Basal', 'Location','best','FontSize',7);

subplot(4,1,4);
stairs(t_control, u_cl, 'k', 'LineWidth', 1.8); hold on;
yline(u_max,'--r','LineWidth',1); yline(u_min,'--b','LineWidth',1);
patch([60 120 120 60],[u_min-0.1 u_min-0.1 u_max+0.1 u_max+0.1], ...
      [1 0.9 0.7],'FaceAlpha',0.2,'EdgeColor','none');
xlabel('Tiempo [min]'); ylabel('u [mU/min]');
title('Señal de control'); grid on; ylim([u_min-0.5, u_max+0.5]);
legend('u(t)','u_{max}','u_{min}','Comida','Location','best','FontSize',7);

sgtitle('MPC – Páncreas Artificial (Modelo de Bergman)', 'FontSize', 13);

% ── Gráficas escenario hipoglucemia ───────────────────────────────────────

%el MPC solo puede inyectar insulina (u ≥ 0), no puede administrar glucagón ni carbohidratos. 
% Entonces ante G₀ = 60 mg/dL, la única acción posible es u = 0, 
% y la recuperación depende enteramente de la dinámica natural del modelo 
% (el término -p1*(G - Gb) que empuja G hacia Gb = 80). 
% El controlador no viola restricciones, pero tampoco puede acelerar la recuperación activamente

t_h = 0:T:sim_tim;
t_uh = 0:T:sim_tim-T;

figure('Name','Escenario Hipoglucemia','Position',[150 150 900 650]);

subplot(3,1,1);
plot(t_h, xx_hypo(1,:), 'b', 'LineWidth', 2); hold on;
yline(Gref_hypo, '--k', 'Referencia (100)', 'LineWidth', 1.5, ...
      'LabelHorizontalAlignment','left');
yline(70, '--r', 'Límite mín. (70)', 'LineWidth', 1.4, ...
      'LabelHorizontalAlignment','left');
yline(180,'--m','Límite máx. (180)','LineWidth',1.2,...
      'LabelHorizontalAlignment','left');
ylabel('G [mg/dL]');
title('Estado 1 – Glucosa  |  G_0 = 60 mg/dL (hipoglucemia)');
legend('G(t)','Referencia','Límite inf.','Límite sup.','Location','best');
ylim([50 190]); grid on;

subplot(3,1,2);
plot(t_h, xx_hypo(2,:), 'r', 'LineWidth', 2); hold on;
yline(0,'--k','Límite inf. (0)','LineWidth',1.2,...
      'LabelHorizontalAlignment','left');
ylabel('X [min^{-1}]');
title('Estado 2 – Acción remota de insulina (X)');
legend('X(t)','Límite inf.','Location','best');
grid on;

subplot(3,1,3);
stairs(t_uh, u_cl_hypo, 'k', 'LineWidth', 2); hold on;
yline(u_max,'--r',sprintf('u_{max} = %g', u_max),'LineWidth',1.2,...
      'LabelHorizontalAlignment','left');
yline(u_min,'--b',sprintf('u_{min} = %g', u_min),'LineWidth',1.2,...
      'LabelHorizontalAlignment','left');
xlabel('Tiempo [min]');
ylabel('u [mU/min]');
title('Señal de control – Escenario hipoglucemia');
legend('u(t)','u_{max}','u_{min}','Location','best');
ylim([u_min-0.5, u_max+0.5]); grid on;

sgtitle('MPC – Escenario de Hipoglucemia  (G_0 = 60 mg/dL)', 'FontSize', 13);

