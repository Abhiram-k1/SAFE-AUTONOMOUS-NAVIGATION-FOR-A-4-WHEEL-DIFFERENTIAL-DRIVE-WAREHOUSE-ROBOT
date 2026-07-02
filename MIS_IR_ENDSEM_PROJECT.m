%% FINAL INTEGRATED MIS + IR PROJECT (MATLAB ONLY)
% Differential Drive Robot with:
% Probability + Optimization + Kinematics + Dynamics + Analysis

clc; clear; close all;

%% =========================================================
% ROBOT PARAMETERS
%% =========================================================
R = 0.05;        % wheel radius (m)
L = 0.20;        % wheel base (m)

%% =========================================================
% SIMULATION PARAMETERS
%% =========================================================
dt = 0.1;
T  = 35;
steps = T/dt;

WORLD_SIZE = 10;
RES = 0.1;
GRID_SIZE = WORLD_SIZE/RES;

%% =========================================================
% PROBABILITY PARAMETERS
%% =========================================================
P_occ = 0.7;
P_free = 0.3;

%% =========================================================
% MAP INITIALIZATION (SCENARIO READY)
%% =========================================================
occGrid = 0.5 * ones(GRID_SIZE, GRID_SIZE);
trueMap = zeros(GRID_SIZE, GRID_SIZE);
trueMap(:, round(6/RES)) = 1;   % obstacle wall

%% =========================================================
% ROBOT STATE
%% =========================================================
x = 1; y = 1; theta = 0;
trajX = []; trajY = [];

%% =========================================================
% GOAL
%% =========================================================
x_goal = 8.5; y_goal = 3.0;
goal_tol = 0.25;

%% =========================================================
% CONTROL & SENSOR
%% =========================================================
beamAngles = [-0.4 -0.2 0 0.2 0.4];
candidateAngles = [-0.6 -0.3 0 0.3 0.6];

%% =========================================================
% LOGGING VARIABLES
%% =========================================================
v_log = []; omega_log = [];
omegaL_log = []; omegaR_log = [];
theta_log = []; risk_log = [];

%% =========================================================
% FIGURE LAYOUT
%% =========================================================
figure('Color','w','Position',[80 80 1500 650]);

ax1 = axes('Position',[0.05 0.12 0.38 0.78]); hold on;
axis equal; axis([0 WORLD_SIZE 0 WORLD_SIZE]); grid on;
title('Goal-Directed Differential Drive Robot');
xlabel('x (m)'); ylabel('y (m)');

plot(x_goal,y_goal,'kx','MarkerSize',12,'LineWidth',2);
trajH = plot(x,y,'b-','LineWidth',1.5);
robotH = plot(x,y,'ro','MarkerFaceColor','r');
headH = quiver(x,y,0,0,'k','LineWidth',2);
lwH = plot(0,0,'gs','MarkerFaceColor','g');
rwH = plot(0,0,'gs','MarkerFaceColor','g');

ax2 = axes('Position',[0.45 0.12 0.32 0.78]);
occH = imagesc(ax2,occGrid); axis equal tight;
colormap(ax2,parula); colorbar;
title('Probabilistic Occupancy Grid');

panel = uipanel('Title','Live System Data',...
    'Position',[0.79 0.12 0.20 0.78]);

infoTxt = uicontrol(panel,'Style','text','Units','normalized',...
    'Position',[0.05 0.05 0.9 0.9],'FontSize',10,...
    'HorizontalAlignment','left');

drawnow;

%% =========================================================
% MAIN LOOP
%% =========================================================
for k = 1:steps

    %% ---------- ADAPTIVE OPTIMIZATION WEIGHTS ----------
    alpha = 1.0; beta = 0.8;

    %% ---------- RISK + GOAL COST ----------
    costs = zeros(length(candidateAngles),1);
    risks = zeros(length(candidateAngles),1);

    for a = 1:length(candidateAngles)
        probs = []; s = 0;
        while s < 3
            s = s + RES;
            xr = x + s*cos(theta + candidateAngles(a));
            yr = y + s*sin(theta + candidateAngles(a));

            if xr<0||yr<0||xr>=WORLD_SIZE||yr>=WORLD_SIZE
                probs(end+1)=1;
            else
                j=floor(yr/RES)+1; i=floor(xr/RES)+1;
                probs(end+1)=occGrid(j,i);
            end
        end
        risk = mean(probs);
        risks(a) = risk;

        if risk > 0.4, alpha = 1.5; end
        if hypot(x-x_goal,y-y_goal) < 2, beta = 1.2; end

        xp = x + cos(theta+candidateAngles(a));
        yp = y + sin(theta+candidateAngles(a));
        goal_cost = hypot(xp-x_goal,yp-y_goal);

        costs(a) = alpha*risk + beta*goal_cost;
    end

    [~,idx] = min(costs);
    omega_cmd = candidateAngles(idx);
    v_cmd = 0.4;

    %% ---------- INVERSE KINEMATICS ----------
    omega_L = (v_cmd - omega_cmd*L/2)/R;
    omega_R = (v_cmd + omega_cmd*L/2)/R;

    %% ---------- FORWARD KINEMATICS ----------
    v = (R/2)*(omega_R + omega_L);
    omega = (R/L)*(omega_R - omega_L);

    %% ---------- STATE UPDATE ----------
    x = x + v*cos(theta)*dt;
    y = y + v*sin(theta)*dt;
    theta = theta + omega*dt;

    trajX(end+1)=x; trajY(end+1)=y;

    %% ---------- BAYESIAN SENSOR UPDATE + BEAMS ----------
    for b = 1:length(beamAngles)
        s = 0;
        while s < 5
            s = s + 0.05;
            xr = x + s*cos(theta+beamAngles(b));
            yr = y + s*sin(theta+beamAngles(b));
            if xr<0||yr<0||xr>=WORLD_SIZE||yr>=WORLD_SIZE, break; end
            j=floor(yr/RES)+1; i=floor(xr/RES)+1;

            if trueMap(j,i)==1
                occGrid(j,i)=(P_occ*occGrid(j,i))/...
                             (P_occ*occGrid(j,i)+P_free*(1-occGrid(j,i)));
                break;
            else
                occGrid(j,i)=(P_free*occGrid(j,i))/...
                             (P_free*occGrid(j,i)+P_occ*(1-occGrid(j,i)));
            end
        end
    end

    %% ---------- LOGGING ----------
    v_log(end+1)=v;
    omega_log(end+1)=omega;
    omegaL_log(end+1)=omega_L;
    omegaR_log(end+1)=omega_R;
    theta_log(end+1)=theta;
    risk_log(end+1)=mean(risks);

    %% ---------- VISUAL UPDATE ----------
    set(trajH,'XData',trajX,'YData',trajY);
    set(robotH,'XData',x,'YData',y);
    set(headH,'XData',x,'YData',y,...
        'UData',0.5*cos(theta),'VData',0.5*sin(theta));

    wl=[x-(L/2)*sin(theta), y+(L/2)*cos(theta)];
    wr=[x+(L/2)*sin(theta), y-(L/2)*cos(theta)];
    set(lwH,'XData',wl(1),'YData',wl(2));
    set(rwH,'XData',wr(1),'YData',wr(2));
    set(occH,'CData',occGrid);

    set(infoTxt,'String',sprintf( ...
        'v = %.2f m/s\nω = %.2f rad/s\nω_L = %.2f rad/s\nω_R = %.2f rad/s\nθ = %.2f rad\nRisk = %.2f',...
        v,omega,omega_L,omega_R,theta,mean(risks)));

    drawnow;

    if hypot(x-x_goal,y-y_goal)<goal_tol, break; end
end

%% =========================================================
% PERFORMANCE METRICS
%% =========================================================
path_length = sum(sqrt(diff(trajX).^2 + diff(trajY).^2));
final_error = hypot(x-x_goal,y-y_goal);
avg_risk = mean(risk_log);

fprintf('\n--- PERFORMANCE METRICS ---\n');
fprintf('Path length      = %.2f m\n',path_length);
fprintf('Final goal error = %.3f m\n',final_error);
fprintf('Average risk     = %.3f\n',avg_risk);

%% =========================================================
% SYSTEM DYNAMICS PLOTS
%% =========================================================
figure;
subplot(2,2,1); plot(v_log); title('v(t)');
subplot(2,2,2); plot(omega_log); title('\omega(t)');
subplot(2,2,3); plot(omegaL_log); title('\omega_L(t)');
subplot(2,2,4); plot(omegaR_log); title('\omega_R(t)');

%% =========================================================
% UNCERTAINTY (ENTROPY MAP)
%% =========================================================
entropyGrid = -occGrid.*log(occGrid+eps) ...
              -(1-occGrid).*log(1-occGrid+eps);

figure;
imagesc(entropyGrid); axis equal tight;
colorbar; title('Occupancy Grid Entropy');

disp('--- SIMULATION COMPLETE ---');
