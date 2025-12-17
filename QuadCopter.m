% Simple nonlinear quadcopter dynamics (no controller) (+) Fin Configuration
% To-Do List:
% 0) Be able to manouver
% 1) Simple 2D Path following algorithm.
% 2) 3D Path follwoing.
% 3) Control Algorithm.
% 4) Navigation and sensor fusion
clear; clc; close all;

%% Physical parameters
m = 1.2;      % Mass (kg)
g = 9.81;     % m/s^2
L = 0.225;    % Arm length from rotor to CG (m)
b = 3e-6;     % Thrust Coefficient
d = 1e-7;     % Drag Coefficient
I = diag([0.014, 0.014, 0.028]); % Inertia matrix, Assume symmetry (Ixx Iyy Izz)

w_hover = sqrt( (m * g)/(4 * b) );

%% Simulation setup
dt = 0.002;       % timestep (s)
Tsim = 5;         % total time (s)
t = 0:dt:Tsim;

% State vector: [x y z vx vy vz phi theta psi p q r]
x = zeros(12,1);

% Initial position (hover start)
x(3) = 40; % height

% Motor speeds (rad/s)
omega = [w_hover*.95; w_hover; w_hover*1.05; w_hover];


%% Helper functions
R_from_euler = @(phi,th,ps) ...
    [cos(th)*cos(ps)                          , cos(th)*sin(ps)                           , -sin(th);
     sin(phi)*sin(th)*cos(ps)-cos(phi)*sin(ps), sin(phi)*sin(th)*sin(ps)+cos(phi)*cos(ps), sin(phi)*cos(th);
     cos(phi)*sin(th)*cos(ps)+sin(phi)*sin(ps), cos(phi)*sin(th)*sin(ps)-sin(phi)*cos(ps), cos(phi)*cos(th)];

%% Preallocate logs
LOG = zeros(length(t), length(x));

%% Simulation loop
for k = 1:length(t)
    phi = x(7); theta = x(8); psi = x(9);
    p = x(10); q = x(11); r = x(12);

    % --- Compute forces and torques ---
    w1 = omega(1); w2 = omega(2); w3 = omega(3); w4 = omega(4);

    % Thrusts per rotor
    T1 = b*w1^2; T2 = b*w2^2; T3 = b*w3^2; T4 = b*w4^2;

    % Total thrust (body z-axis)
    T = T1 + T2 + T3 + T4;

    % Torques
    tau_phi   = L * b * (w4^2 - w2^2);
    tau_theta = L * b * (w3^2 - w1^2);
    tau_psi   = d * (w1^2 - w2^2 + w3^2 - w4^2);
    tau = [tau_phi; tau_theta; tau_psi];

    % Rotation matrix
    R = R_from_euler(phi, theta, psi);

    % Translational acceleration (world frame)
    acc = (1/m) * (R * [0; 0; T]) - [0; 0; g];

    % Rotational acceleration
    omega_b = [p; q; r];
    omega_dot = I \ (tau - cross(omega_b, I * omega_b));

    % Euler angle rates
    W = [1, sin(phi)*tan(theta), cos(phi)*tan(theta);
         0, cos(phi), -sin(phi);
         0, sin(phi)/cos(theta), cos(phi)/cos(theta)];
    euler_dot = W * omega_b;

    % --- Integrate ---
    x(1:3)   = x(1:3) + x(4:6)*dt;       % pos
    x(4:6)   = x(4:6) + acc*dt;          % vel
    x(7:9)   = x(7:9) + euler_dot*dt;    % angles
    x(10:12) = x(10:12) + omega_dot*dt;  % ang vel

    # Ensure that the drone doesn't go into the ground
    if x(3) < 0
      x(3) = 0;
      x(4:6) = [0; 0; 0]; % stop velocity on ground
    endif

    % Log
    LOG(k,:) = x';
end

%% Plot results
figure;
subplot(3,1,1);
plot(t, LOG(:,1:3));
ylabel('Position (m)');
legend('x','y','z');
title('Quadcopter Translational Motion');

subplot(3,1,2);
plot(t, LOG(:,7:9));
ylabel('Angles (rad)');
legend('\phi (roll)','\theta (pitch)','\psi (yaw)');
title('Attitude');

subplot(3,1,3);
plot(t, LOG(:,10:12));
ylabel('Angular rates (rad/s)');
legend('p','q','r');
xlabel('Time (s)');
title('Body Rates');

figure
plot3(LOG(:,1),LOG(:,2),LOG(:,3))
