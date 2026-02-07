function [ FIV3, FIV3min, FIV3_Vect, TimeFIV] = Compute_FIV3_MBH(ag,dt,T,alpha,N)
%
% Routine used to compute the FIV3 definition from the JSE paper
% Originally developed by Héctor Dávalos and Eduardo Miranda on 2017
% Minor adjustments by Prof. Pablo Heresi on 2024
% The function requires the Matlab SIGNAL PROCESSING TOOLBOX
%
% INPUTS
% ag: accelerogram in [g]
% dt: time step in [s]
% T: conditioning period in [s]
% alpha: period dependency used to add accelerations (use alpha = 0.7 for FIV3)
% N: number of pulses considered (use N = 3 for FIV3)
%
% OUTPUTS
% FIV3: Filtered incremental velocity 3 (if N = 3 & alpha = 0.7) in cm/s
% FIV3min: The largest filtered incremental velocity with the opposite
%          polarity of FIV3
% FIV3_Vect: vector with the N pulse segments used in the computation of FIV
% Time: cell with the N time vectors of FIV3_Vect
%

f_high = 1;
order = 2;

[ ag ] = LowPassFilter(ag,dt,f_high,order);

pos=floor(alpha*T/dt);
ag = ag*980.66;
AlphaIV = zeros(length(ag)-pos,1);

for m=1:length(ag)-pos
    AlphaIV(m,1)=(sum(ag(m:m+pos)))*dt;
end

[PosPeaks, ~] = findpeaks(AlphaIV);
[NegPeaks, ~] = findpeaks(-AlphaIV);

Aux1 = sort(PosPeaks,'Descend');
if length(Aux1)<N
    PosAlphaIV = Aux1(1:end);
else
    PosAlphaIV = Aux1(1:N);
end

Aux2 = sort(NegPeaks,'Descend');
if length(Aux2)<N
    NegAlphaIV = Aux2(1:end);
else
    NegAlphaIV = Aux2(1:N);
end

PosTime = zeros(length(PosAlphaIV),1);
NegTime = zeros(length(NegAlphaIV),1);

TimeFIV = dt:dt:length(ag)*dt;

Aux3 = min([N,length(PosAlphaIV),length(NegAlphaIV)]);
for i=1:Aux3
    PosTime(i) = TimeFIV(AlphaIV==PosAlphaIV(i));
    NegTime(i) = TimeFIV(AlphaIV==NegAlphaIV(i)*-1);
end

FIV3 = max([sum(PosAlphaIV), sum(NegAlphaIV)]);
FIV3min = min([sum(PosAlphaIV), sum(NegAlphaIV)]);

if sum(PosAlphaIV)>sum(NegAlphaIV)
    FIV3_Vect = PosAlphaIV;
    TimeFIV = PosTime;
else
    FIV3_Vect = -NegAlphaIV;
    TimeFIV = NegTime;
end

end

% Function used to perform low-pass butterworth filtering.
function [ filtered_ag ] = LowPassFilter(ag,dt,f_high,order)
fs=1/dt; %Sampling frequency

%LowerFreq=f_low;
UpperFreq=f_high;

%fc=LowerFreq/(fs/2);
fc=UpperFreq/(fs/2);

%Butterworth
[b, a] = butter(order, fc, 'low');

filtered_ag= filter(b,a,ag)';

end

