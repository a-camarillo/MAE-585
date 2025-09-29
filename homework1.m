%[text] ## Homework 1
%[text] Anthony Camarillo
%[text] ### Problem 1
lvlh_I = [0.707 0 0.707; 0 1 0; -0.707 0 0.707;];
body_I = [1 0 0; 0 0.5 -0.866; 0 0.866 0.5;];
%[text] a) What is the DCM of spacecraft body wrt LVLH?
%[text] To get the DCM of the body wrt LVLH
%[text] $ C\_{B/LVLH} = C\_{B/I}C\_{I/LVLH} $
body_lvlh = body_I*lvlh_I' %[output:2fd8e95b]
%[text] b)
%[text] $ \\omega\_{lvlh/I} = \\left\[\\matrix{0 \\cr 0.001803 \\cr 0}\\right\] rad/s $
%[text] $ \\omega\_{B/I} = \\left\[\\matrix{-0.004 \\cr 0.005 \\cr 0.002}\\right\] rad/s $
%[text] What is the angular velocty of body wrt lvlh in the body frame?
%[text] To get the angular velocity of the body wrt LVLH in the body frame we need
%[text] $ \\omega^{B}\_{B/LVLH} = \\omega^{B}\_{B/I} - C\_{B/LVLH}\\omega\_{LVLH/I} $
omega_body_I = [-0.004; 0.005; 0.002;];
omega_lvlh_I = [0; 0.001803; 0;];
omega_body_lvlh = omega_body_I - body_lvlh*omega_lvlh_I %[output:5807b1c5]
%[text] ### Problem 2
%[text] $ \\omega^{B}\_{B} = \\left\[\\matrix{-0.01 \\cr -0.005 \\cr 0.002}\\right\] rad/s $
%[text] angular velocity of the body is constant
%[text] a) After 30 seconds, what is the $C\_{B/I}$? What is the principal axis and principal angle of rotation? What are 3-2-1 Euler angles? Quaternion?
%[text] To get the angular position after 30 seconds we can use
%[text] $ \\theta(0) = 0 $
%[text] $ \\theta(30) = \\theta(0) + \\dot{\\theta}dt $
omega_body = [-0.01; -0.005; 0.002;];
dt = 30;
theta_body = norm(omega_body)*dt %[output:0891b80f]

Omega = [0 -omega_body(3) omega_body(2); omega_body(3) 0 -omega_body(1); -omega_body(2) omega_body(1) 0;];
C_body_I = eye(3)*expm(-Omega*dt) %[output:46c03eea]
%[text] To get principal axis
e = (1/2*sin(theta_body))*[C_body_I(2,3)-C_body_I(3,2); C_body_I(3,1)-C_body_I(1,3); C_body_I(1,2)-C_body_I(2,1);] %[output:0876d1db]
%[text] To get 3-2-1 Euler angles
phi = atan2(C_body_I(2,3),C_body_I(3,3))  %[output:019dd5cf]
theta = -asin(C_body_I(1,3))  %[output:1ba03d44]
psi = atan2(C_body_I(1,2),C_body_I(1,1))  %[output:065ad6e9]
%[text] To get quaternion
q4 = 0.5*sqrt(1 + C_body_I(1,1) + C_body_I(2,2) + C_body_I(3,3));
q1_3 = 1/(4*q4)*[C_body_I(2,3)-C_body_I(3,2); C_body_I(3,1)-C_body_I(1,3); C_body_I(1,2)-C_body_I(2,1);];
q = [q1_3; q4;] %[output:36e07450]
%[text] b) What is initial angular velocity and angular velocity after 30 seconds in the inertial frame?
%[text] Initial angular velocity in the inertial frame is given by
%[text] $\\omega^{I}\_{B/I} = C(0)\_{B/I}^T \\omega^{B}\_{B/I} $
omega_body_I_initial = eye(3)'*omega_body %[output:6978e31a]
%[text] To get the angular velocity after 30 seconds in the inertial frame
%[text] $\\omega^{I}\_{B/I} = C(30)\_{B/I}^T \\omega^{B}\_{B/I} $
omega_body_I_final = C_body_I'*omega_body %[output:52b0eb29]
%[text] Problem 3
%[text] Initial attitude is given by the orientation matrix
%[text] $C\_{1B/I} = \\left\[\\matrix{1 & 0 & 0 \\cr 0 & \\sqrt{2}/2 & -\\sqrt{2}/2 \\cr 0 & \\sqrt{2}/2 & \\sqrt{2}/2}\\right\]$
%[text] Final attitude is given by the orientation matrix
%[text] $C\_{2B/I} = \\left\[\\matrix{\\sqrt{3}/2 & 0.5 & 0 \\cr -0.5 & \\sqrt{3}/2 & 0 \\cr 0 & 0 & 1}\\right\]$
%[text] a) Give a formula for the matrix function $\\textbf{C}(t), 0 \<= t \<= 10 s$ that represents the rest-to-rest maneuver
%[text] To get the matrix function C(t)
%[text] $ \\textbf{C}(t) = cos(\\theta(t))\\textbf{I} + (1 - cos(\\theta(t)))\\textbf{e}\\textbf{e}^T - sin(\\theta(t))\\textbf{E} $
%[text] For a rest-to-rest maneuver we can use for initial conditions
%[text] $ \\theta(0) = 0, \\theta(10) = \\alpha, \\dot{\\theta}(0) = 0, \\dot{\\theta}(10) = 0 $
%[text] We can use a cubic polynomial to satisfy these conditions
%[text] $ \\theta(t) = at^3 + bt^2 + ct + d $
%[text] Solving for the coefficients we get
%[text] $ \\theta(t) = \\frac{-\\alpha}{1400}t^3 + \\frac{3\\alpha}{280}t^2 $
%[text] The function $\\textbf{C}(t)$ is then
%[text] $ \\textbf{C}(t) = cos(\\frac{-\\alpha}{1400}t^3 + \\frac{3\\alpha}{280}t^2)\\textbf{I} + (1 - cos(\\frac{-\\alpha}{1400}t^3 + \\frac{3\\alpha}{280}t^2))\\textbf{e}\\textbf{e}^T - sin(\\frac{-\\alpha}{1400}t^3 + \\frac{3\\alpha}{280}t^2)\\textbf{E} $
%[text] b) What is the corresponding angular velocity vector function $\\mathbf{\\omega}(t)$?
%[text] Angular Velocity can be found from
%[text] $ \\mathbf{\\omega}(t) = \\dot{\\theta}(t)\\textbf{e} $
%[text] therefore
%[text] $ \\mathbf{\\omega}(t) = (\\frac{-3\\alpha}{1400}t^2 + \\frac{6\\alpha}{280}t)\\textbf{e} $

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:2fd8e95b]
%   data: {"dataType":"matrix","outputData":{"columns":3,"name":"body_lvlh","rows":3,"type":"double","value":[["0.7070","0","-0.7070"],["-0.6123","0.5000","-0.6123"],["0.3535","0.8660","0.3535"]]}}
%---
%[output:5807b1c5]
%   data: {"dataType":"matrix","outputData":{"columns":1,"name":"omega_body_lvlh","rows":3,"type":"double","value":[["-0.0040"],["0.0041"],["0.0004"]]}}
%---
%[output:0891b80f]
%   data: {"dataType":"textualVariable","outputData":{"name":"theta_body","value":"0.3407"}}
%---
%[output:46c03eea]
%   data: {"dataType":"matrix","outputData":{"columns":3,"name":"C_body_I","rows":3,"type":"double","value":[["0.9871","0.0811","0.1382"],["-0.0366","0.9537","-0.2987"],["-0.1560","0.2898","0.9443"]]}}
%---
%[output:0876d1db]
%   data: {"dataType":"matrix","outputData":{"columns":1,"name":"e","rows":3,"type":"double","value":[["-0.0983"],["-0.0492"],["0.0197"]]}}
%---
%[output:019dd5cf]
%   data: {"dataType":"textualVariable","outputData":{"name":"phi","value":"-0.3063"}}
%---
%[output:1ba03d44]
%   data: {"dataType":"textualVariable","outputData":{"name":"theta","value":"-0.1386"}}
%---
%[output:065ad6e9]
%   data: {"dataType":"textualVariable","outputData":{"name":"psi","value":"0.0820"}}
%---
%[output:36e07450]
%   data: {"dataType":"matrix","outputData":{"columns":1,"name":"q","rows":4,"type":"double","value":[["-0.1493"],["-0.0746"],["0.0299"],["0.9855"]]}}
%---
%[output:6978e31a]
%   data: {"dataType":"matrix","outputData":{"columns":1,"name":"omega_body_I_initial","rows":3,"type":"double","value":[["-0.0100"],["-0.0050"],["0.0020"]]}}
%---
%[output:52b0eb29]
%   data: {"dataType":"matrix","outputData":{"columns":1,"name":"omega_body_I_final","rows":3,"type":"double","value":[["-0.0100"],["-0.0050"],["0.0020"]]}}
%---
