%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Time domain Ringin.m
% Code04
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear; clc; close all;
FsIn=44100; FsOut=96000;
Trec=20;                       % seconds: longer record, less periodic wrap-around
Tp=0.010;                     % rectangular pulse duration (10 ms)
Lvalues=200:200:2200;         % 11 values, same bins for all tapers
R_dB=150;                     % DDC target attenuation (design parameter)
Cheb_dB=150;                  % conventional Dolph-Chebyshev design target
threshold_dB=-150;              % relative to each output peak, consistent with paper terminology
observation_s=4.5;            % inspect up to 4.5 seconds outward from each edge
edge_guard_s=0;              % include ALL exterior samples; no artificial guard
methods={'Ideal sinc (no taper)','Cosine','Hann','Blackman','Chebyshev','DDC'};
% N and Nout are the numbers of input and output samples.
% Both represent the same physical recording duration.
N=FsIn*Trec; Nout=FsOut*Trec; M=min(N,Nout);
assert(N==round(N) && Nout==round(Nout) && mod(N,2)==0 && mod(Nout,2)==0);
assert(all(Lvalues>2 & Lvalues<N/2) && observation_s<Trec/2-Tp/2);
% Input pulse: choose exact integer count of high samples, centered.
Np=round(Tp*FsIn); assert(mod(Np,2)==1,'Choose an odd number of pulse samples');
x=zeros(1,N); first=N/2-floor(Np/2)+1; last=first+Np-1;
x(first:last)=1;
% Discrete-time pulse edges halfway between last 0 and first 1 samples.
edgeL=((first-1.5)-N/2)/FsIn;
edgeR=((last-0.5)-N/2)/FsIn;
tOut=((0:Nout-1)-Nout/2)/FsOut;
idxL=find(tOut>=edgeL-observation_s & tOut<=edgeL-edge_guard_s);
idxR=find(tOut>=edgeR+edge_guard_s & tOut<=edgeR+observation_s);
dL=edgeL-tOut(idxL); dR=tOut(idxR)-edgeR;
%% 2. Input spectrum and FFT zero-padding indices
% fftshift centers the DC component, making symmetric taper placement
% around the positive and negative frequency limits straightforward.
X=fftshift(fft(ifftshift(x)));
insert=(Nout-N)/2+(1:N);
ka=abs(-N/2:N/2-1);
relativeThreshold=10^(threshold_dB/20);
numRows=(numel(Lvalues)*5)+1;
Lcol=zeros(numRows,1); Method=cell(numRows,1);
Tleft=nan(numRows,1); Tright=nan(numRows,1);
Tmax=nan(numRows,1); Ttotal=nan(numRows,1); Censored=false(numRows,1);
MaxAbsLeft=zeros(numRows,1); MaxAbsRight=zeros(numRows,1);
row=0;
%% 3. Untapered periodic FFT baseline
% This reference is computed without spectral tapering. It is periodic
% because a finite-length DFT represents a periodically repeated record.
% No-taper reference (same input, FFT padding, normalization).
H0=ones(1,N); H0(1)=0; % even-length input Nyquist: unique bin omitted
% Reference is bandlimited periodic sinc reconstruction at FsOut.
% Keeping Nyquist bin zero is consistent with all five tapered cases.
row=row+1;
[Lcol,Method,Tleft,Tright,Tmax,Censored,MaxAbsLeft,MaxAbsRight,yr0]= ...
    measure_one(row,0,methods{1},H0,X,N,Nout,insert,idxL,idxR,dL,dR, ...
    relativeThreshold,observation_s,Lcol,Method,Tleft,Tright,Tmax,Censored,MaxAbsLeft,MaxAbsRight);
fprintf('Reference periodic ideal sinc: T150 left=%.4f ms, right=%.4f ms, censored=%d\n', ...
    Tleft(row),Tright(row),Censored(row));
%% 4. Independent numerical consistency check
% Compare two mathematical representations of the same PERIODIC
% reconstruction at selected times; this does not validate the taper
% designs or the separate APERIODIC sinc reference.
% Independent exact PERIODIC sinc/Dirichlet reconstruction at selected times.
% It must agree with the Fourier series of the FFT reference.
checkTimes=edgeR+[0.00013 0.00137 0.0123 0.0517];
samplePositions=((first:last)-1-N/2)/FsIn;
checkDirect=zeros(size(checkTimes));
for j=1:numel(checkTimes)
    u=FsIn*(checkTimes(j)-samplePositions);
    checkDirect(j)=sum(periodic_dirichlet_without_nyquist(u,N));
end
checkFFT=zeros(size(checkTimes));
% Exact continuous-time trigonometric reconstruction of the FFT spectrum.
% This checks the periodic bandlimited reference without linear interpolation.
for j=1:numel(checkTimes)
    phase=exp(1i*2*pi*(-N/2:N/2-1)*checkTimes(j)/Trec);
    checkFFT(j)=real(sum(X.*H0.*phase)/N);
end
fprintf('Periodic sinc/FFT Fourier-series consistency max error: %.3g\n', ...
    max(abs(checkDirect-checkFFT)));
assert(max(abs(checkDirect-checkFFT))<1e-9, ...
    'Reference consistency failed: check indexing and Fourier normalization');
%% 5. Select one taper length for detailed waveform plots
% The L sweep is used for the T150 comparison. Full-resolution signals
% are retained only at exampleL to limit memory consumption.
% Store only data needed for the three requested figures.
exampleL=1000;
fullPlotIdx=find(tOut>=-1.0 & tOut<=1.0);
fullPlotT=tOut(fullPlotIdx);
fullWaveforms=nan(5,numel(fullPlotIdx));
fullPeaks=nan(5,1);
fullTailLeft=nan(5,numel(idxL));
fullTailRight=nan(5,numel(idxR));
fullTailPeaks=nan(5,1);
%% 6. Sweep taper lengths and reconstruct the output signals
% Every method uses the same number L of frequency bins in the
% transition region, providing a controlled comparison of taper width.
for a=1:numel(Lvalues)
    L=Lvalues(a);
    % All methods have identical transition-bin width L/Trec Hz.
    % 0 -> passband end, 1 -> Nyquist edge. All transitions are
    % generated as smooth decreasing arrays of exactly L samples.
    u=(0:L-1)'/L;
    % Sine is half a raised sine, not the conventional time-domain sine window.
    sineT=cos(pi*u/2);
    hannT=0.5*(1+cos(pi*u));
    blackmanT=0.42+0.5*cos(pi*u)+0.08*cos(2*pi*u);
    % Standard Dolph-Chebyshev window as transition DIFFERENCE KERNEL:
    % centered symmetric kernel of L taps, cumulative from high to low.
    % Explicit construction without Signal Processing Toolbox.
    chebK=cheb_kernel(L,Cheb_dB);
    chebT=flipud(cumsum(flipud(chebK)));
    ddcK=ddc_kernel_paper(L,M,R_dB);
    ddcT=flipud(cumsum(flipud(ddcK)));
    transitions={sineT,hannT,blackmanT,chebT,ddcT};
    for b=1:5
        v=transitions{b};
        assert(numel(v)==L && all(isfinite(v)));
        % Form the two-sided spectral response: passband bins remain 1,
        % while the L bins nearest each Nyquist edge receive the taper.
        H=ones(1,N); H(1)=0;
        ix=(ka>=N/2-L & ka<N/2);
        q=ka(ix)-(N/2-L)+1;
        H(ix)=v(q);
        assert(max(abs(H-circshift(fliplr(H),[0,1])))<1e-8);
        row=row+1;
        [Lcol,Method,Tleft,Tright,Tmax,Censored,MaxAbsLeft,MaxAbsRight,yr]= ...
            measure_one(row,L,methods{b+1},H,X,N,Nout,insert,idxL,idxR,dL,dR, ...
            relativeThreshold,observation_s,Lcol,Method,Tleft,Tright,Tmax,Censored,MaxAbsLeft,MaxAbsRight);
        fprintf('L=%4d %-10s T150 left=%9.4f right=%9.4f ms | censored=%d\n', ...
            L,methods{b+1},Tleft(row),Tright(row),Censored(row));
        if L==exampleL
            fullWaveforms(b,:)=yr(fullPlotIdx);
            fullPeaks(b)=max(abs(yr));
            fullTailLeft(b,:)=abs(yr(idxL));
            fullTailRight(b,:)=abs(yr(idxR));
            fullTailPeaks(b)=max(abs(yr));
        end
    end
end
%% 7. Save the edge-based T150 measurements
% Report both sides separately and their sum. A NaN indicates that the
% corresponding tail was censored at the observation boundary.
Ttotal=Tleft+Tright; % operational two-sided duration outside rectangle
Results=table(Lcol,Method,Tleft,Tright,Ttotal,Tmax,Censored,MaxAbsLeft,MaxAbsRight, ...
    'VariableNames',{'L_bins','Method','Pre_T150_ms','Post_T150_ms', ...
    'Total_T150_ms','WorstEdge_T150_ms','Censored','MaxTailLeft','MaxTailRight'});
writetable(Results,'RECT_T150_TOTAL_FIVE_WINDOWS.csv');
disp(Results);
%% 8. Figure 1 - Total exterior ringing duration versus taper length
% Smaller values indicate earlier last threshold exceedances in the
% observed exterior regions; they are not a complete fidelity metric.
%% FIGURE 1: Total exterior T150 versus L
f=figure('Color','w','Position',[80 80 1000 650]); hold on;
for b=1:5
    ix=strcmp(Method,methods{b+1});
    plot(Lcol(ix),Ttotal(ix),'-o','LineWidth',1.4, ...
        'DisplayName',methods{b+1});
end
xlabel('L (frequency bins)');
ylabel('Total exterior T150 = pre + post (ms)');
title(sprintf('Rectangular pulse T150 | Fs %d to %d Hz | record %g s',FsIn,FsOut,Trec));
legend('Location','best'); grid on;
savefig(f,'RECT_T150_TOTAL_VS_L.fig');
exportgraphics(f,'RECT_T150_TOTAL_VS_L.png','Resolution',200);

%% 9. Figure 2 - Full pulse and reconstructed waveforms
% Plot the original samples, an aperiodic ideal sinc reconstruction,
% and all five tapered FFT-SRC outputs on the same linear amplitude axis.
% A MATLAB .fig file retains the data for interactive zooming.
%% FIGURE 2: Full pulse +/- 1000 ms, linear amplitude, zoomable
% Aperiodic ideal sinc calculated on ALL 96 kHz output times in this view.
% This is the direct sinc sum, not the periodic untapered FFT baseline.
tInput=((0:N-1)-N/2)/FsIn;
inputPlotIdx=find(tInput>=-1.0 & tInput<=1.0);
samplePositions=((first:last)-1-N/2)/FsIn;
fprintf('Computing aperiodic ideal sinc on the full +/-1000 ms plot grid...\n');
fullSinc=direct_aperiodic_sinc(fullPlotT,samplePositions,FsIn);
f=figure('Color','w','Position',[80 80 1300 720]); hold on;
stairs(1000*tInput(inputPlotIdx),x(inputPlotIdx),'k', ...
    'LineWidth',1.0,'DisplayName','Input 44.1 kHz');
plot(1000*fullPlotT,fullSinc,'Color',[0.85 0.30 0.10], ...
    'LineWidth',1.0,'DisplayName','Aperiodic ideal sinc');
for b=1:5
    plot(1000*fullPlotT,fullWaveforms(b,:), ...
        'LineWidth',1.0,'DisplayName',methods{b+1});
end
plot(1000*[edgeL edgeL],[-0.3 1.3],'k:','HandleVisibility','off');
plot(1000*[edgeR edgeR],[-0.3 1.3],'k:','HandleVisibility','off');
% A single threshold pair is a visual guide; each method's T150 uses
% its own full-output peak, as measured by measure_one().
plotThreshold=max([max(abs(fullSinc)),fullPeaks(:).'])*relativeThreshold;
plot([-1000 1000],[plotThreshold plotThreshold],'m--', ...
    'LineWidth',1.4,'DisplayName','+ amplitude threshold (-150 dB)');
plot([-1000 1000],[-plotThreshold -plotThreshold],'m--', ...
    'LineWidth',1.4,'DisplayName','- amplitude threshold (-150 dB)');
xlabel('Time relative to record center (ms)'); ylabel('Linear amplitude');
title(sprintf('Rectangular pulse: input and FFT-SRC outputs | L=%d | %.1f to %.1f kHz', ...
    exampleL,FsIn/1000,FsOut/1000));
xlim([-1000 1000]); ylim([-0.3 1.3]); grid on;
legend('Location','bestoutside');
savefig(f,sprintf('RECT_FULL_PULSE_ZOOMABLE_L%d.fig',exampleL));
exportgraphics(f,sprintf('RECT_FULL_PULSE_2000MS_L%d.png',exampleL),'Resolution',200);

%% 10. Figure 3 - Verify the last threshold crossing on both sides
% At each distance from an edge, the future-maximum envelope records the
% largest absolute sample at that distance or farther away, up to 4.5 s.
% Its crossing of -150 dB identifies the last observed exceedance.
%% FULL-OBSERVATION T150 VERIFICATION (not the short waveform excerpt)
% For each distance d, the reverse cumulative maximum is the maximum
% amplitude at ANY sampled distance >= d within the 4.5-second window.
% This makes the last threshold exceedance easy to verify visually.
% It is an observed finite-window envelope, NOT an analytic tail bound.
f=figure('Color','w','Position',[70 70 1350 800]);
for side=1:2
    subplot(1,2,side); hold on;
    if side==1
        dist=1000*dL; tails=fullTailLeft;
        t150col='Pre_T150_ms'; sideTitle='Pre-ringing (left edge)';
    else
        dist=1000*dR; tails=fullTailRight;
        t150col='Post_T150_ms'; sideTitle='Post-ringing (right edge)';
    end
    [distSorted,order]=sort(dist,'ascend');
    for b=1:5
        a=tails(b,order)/fullTailPeaks(b);
        % Future maximum: every point represents the worst remaining
        % oscillation in the observed tail, including distant revivals.
        envelope=flip(cummax(flip(a)));
        envelopeDB=20*log10(max(envelope,realmin));
        plot(distSorted,envelopeDB,'LineWidth',1.35, ...
            'DisplayName',methods{b+1});
        rr=find(Lcol==exampleL & strcmp(Method,methods{b+1}),1);
        if ~Censored(rr)
            tmp=Results.(t150col); t150=tmp(rr);
            plot(t150,threshold_dB,'o','MarkerSize',7,'LineWidth',1.3, ...
                'HandleVisibility','off');
        end
    end
    yline(threshold_dB,'k--','-150 dB','LineWidth',1.4, ...
        'HandleVisibility','off');
    xlabel('Distance from pulse edge (ms)');
    ylabel('Future-maximum amplitude (dB re own output peak)');
    title(sprintf('%s | L=%d',sideTitle,exampleL));
    xlim([0 observation_s*1000]); ylim([-190 5]); grid on;
    if side==2, legend('Location','best'); end
end
exportgraphics(f,sprintf('RECT_T150_FULL_TAIL_ENVELOPE_L%d.png',exampleL),'Resolution',200);
fprintf('Saved Figures 1-3: T150 vs L, full pulse, and full-tail envelope.\n');
fprintf('Note: T150 is an edge-based finite-observation metric, not impulse T150.\n');

%% 11. Figure 4 - Actual post-ringing amplitude versus time (Hann/Chebyshev/DDC)
% Compare the actual oscillatory tails, not the future-maximum envelope.
% Time zero is the falling (right) edge of the 10-ms rectangular pulse.
% The 0..500 ms view shows near- and intermediate-tail behavior.
% The full 4.5-s observation is still used for the T150 measurements above.
compareIdx=[2 4 5];  % method indices: Hann, Chebyshev, DDC
compareNames=methods(compareIdx+1);
maxDisplay_ms=500;
viewMask=(dR>=0 & dR<=maxDisplay_ms/1000);
figure4=figure('Color','w','Position',[90 90 1250 650]); hold on;
for j=1:numel(compareIdx)
    b=compareIdx(j);
    % Each method is normalized by its own full-output peak, as for T150.
    relativeAmplitude=fullTailRight(b,viewMask)/fullTailPeaks(b);
    amplitudeDB=20*log10(max(relativeAmplitude,realmin));
    plot(1000*dR(viewMask),amplitudeDB,'LineWidth',0.8, ...
        'DisplayName',compareNames{j});
end
yline(threshold_dB,'k--',sprintf('%g dB threshold',threshold_dB), ...
    'LineWidth',1.3,'HandleVisibility','off');
xlabel('Time after falling edge (ms)');
ylabel('Absolute post-ringing amplitude (dB re own output peak)');
title(sprintf('Actual post-ringing oscillations | L=%d | %.1f to %.1f kHz', ...
    exampleL,FsIn/1000,FsOut/1000));
xlim([0 maxDisplay_ms]); ylim([-190 5]);
legend('Location','best'); grid on;
savefig(figure4,sprintf('RECT_ACTUAL_POST_RINGING_L%d.fig',exampleL));
exportgraphics(figure4,sprintf('RECT_ACTUAL_POST_RINGING_L%d.png',exampleL), ...
    'Resolution',200);
fprintf('Saved Figure 4: actual post-ringing comparison for Hann, Chebyshev, DDC.\n');

%% 12. Figure 5 - Link spectral transition to observed post-ringing
% Controlled comparison: identical pulse, sample rates, and L=1000.
% Left: exact taper multipliers used in the FFT-SRC algorithm.
% Right: future-maximum post-ringing envelope from the SAME output signals.
% The envelope helps identify the last -150 dB crossing without claiming
% that spectral-transition shape alone proves a causal mechanism.
L=exampleL;
u=(0:L-1)'/L;
hannT=0.5*(1+cos(pi*u));
chebK=cheb_kernel(L,Cheb_dB);
chebT=flipud(cumsum(flipud(chebK)));
ddcK=ddc_kernel_paper(L,M,R_dB);
ddcT=flipud(cumsum(flipud(ddcK)));
transitionSet={hannT,chebT,ddcT};
compareColors=[0.000 0.447 0.741; 0.850 0.325 0.098; 0.929 0.694 0.125];
% Include 100 unmodified passband bins to show where the taper begins.
preBins=100;
transitionFreq=(N/2-L:N/2-1)'/Trec/1000; % kHz
preFreq=(N/2-L-preBins:N/2-L-1)'/Trec/1000;
figure5=figure('Color','w','Position',[70 70 1450 620]);
subplot(1,2,1); hold on;
for j=1:numel(compareIdx)
    plot([preFreq;transitionFreq],[ones(preBins,1);transitionSet{j}], ...
        'Color',compareColors(j,:),'LineWidth',1.6,'DisplayName',compareNames{j});
end
xlabel('Input frequency (kHz)'); ylabel('Spectral multiplier H(f)');
title(sprintf('Spectral transition near Nyquist | L=%d',exampleL));
xlim([min(preFreq), FsIn/2000]); ylim([-0.05 1.05]); grid on;
legend('Location','best');
subplot(1,2,2); hold on;
[distSorted,order]=sort(1000*dR,'ascend');
for j=1:numel(compareIdx)
    b=compareIdx(j);
    normalizedTail=fullTailRight(b,order)/fullTailPeaks(b);
    futureMax=flip(cummax(flip(normalizedTail)));
    futureMaxDB=20*log10(max(futureMax,realmin));
    plot(distSorted,futureMaxDB,'Color',compareColors(j,:), ...
        'LineWidth',1.4,'DisplayName',compareNames{j});
end
yline(threshold_dB,'k--',sprintf('%g dB',threshold_dB),'HandleVisibility','off');
xlabel('Time after falling edge (ms)');
ylabel('Future-maximum ringing (dB re own output peak)');
title('Observed post-ringing tail (same L and pulse)');
xlim([0 500]); ylim([-190 5]); grid on; legend('Location','best');
sgtitle('Frequency-domain taper versus time-domain ringing');
savefig(figure5,sprintf('RECT_TRANSITION_VS_RINGING_L%d.fig',exampleL));
exportgraphics(figure5,sprintf('RECT_TRANSITION_VS_RINGING_L%d.png',exampleL), ...
    'Resolution',200);
fprintf('Saved Figure 5: spectral transition and post-ringing envelope comparison.\n');

% LOCAL FUNCTION: Perform frequency-domain resampling and measure ringing.
% Zero-padding changes the spectral sampling grid; Nout/N restores the
% amplitude after MATLAB's inverse-FFT normalization.
function [Lc,Mc,Tl,Tr,Tm,C,Al,Ar,y]=measure_one(r,L,name,H,X,N,Nout,insert,iL,iR,dL,dR,thr,obs,Lc,Mc,Tl,Tr,Tm,C,Al,Ar)
    Y=zeros(1,Nout); Y(insert)=X.*H;
    y=real(fftshift(ifft(ifftshift(Y))))*(Nout/N);
    % Relative-to-peak threshold (paper's definition), not fixed dBFS.
    peak=max(abs(y));
    assert(isfinite(peak) && peak>0);
    actualThreshold=thr*peak;
    left=abs(y(iL)); right=abs(y(iR));
    Al(r)=max(left); Ar(r)=max(right);
    hitsL=find(left>=actualThreshold); hitsR=find(right>=actualThreshold);
    Lc(r)=L; Mc{r}=name;
    if isempty(hitsL), Tl(r)=0; else, Tl(r)=1000*max(dL(hitsL)); end
    if isempty(hitsR), Tr(r)=0; else, Tr(r)=1000*max(dR(hitsR)); end
    % Censor if last observed sample is still above threshold.
    % The last-hit metric is bounded by the observation window; no claim
    % is made about behavior beyond it, even for uncensored results.
    cL=any(left(dL>=obs-0.010)>=actualThreshold);
    cR=any(right(dR>=obs-0.010)>=actualThreshold);
    C(r)=cL||cR;
    if cL, Tl(r)=NaN; end
    if cR, Tr(r)=NaN; end
    Tm(r)=max(Tl(r),Tr(r));
end

% LOCAL FUNCTION: Evaluate the periodic bandlimited interpolation kernel.
% Used only for the independent untapered-reference consistency test.
function y=periodic_dirichlet_without_nyquist(u,N)
    % Exact N-periodic bandlimited interpolation kernel for even N with
    % k = -(N/2-1),...,N/2-1; DC included, Nyquist omitted.
    % K(u) = sin(pi*(N-1)*u/N)/(N*sin(pi*u/N)).
    y=zeros(size(u));
    den=sin(pi*u/N); small=abs(den)<1e-12;
    y(~small)=sin(pi*(N-1)*u(~small)/N)./(N*den(~small));
    % At integer multiples of N, the kernel tends to (N-1)/N.
    y(small)=(N-1)/N;
end

% LOCAL FUNCTION: Construct a symmetric Dolph-Chebyshev kernel.
% Its normalized cumulative sum defines the spectral transition.
function S=cheb_kernel(L,atten_dB)
    % Conventional Dolph-Chebyshev window sampled on centered length-L grid.
    % DFT-based exact construction for even L, normalized to sum 1.
    % Inspired by the standard frequency-domain Chebyshev definition.
    order=L-1; beta=cosh(acosh(10^(atten_dB/20))/order);
    k=(0:L-1)'; x=beta*cos(pi*k/L);
    p=chebT_real(order,x);
    % Even L: half-sample phase compensation for symmetric real window.
    p=p.*exp(1i*pi*k/L);
    W=real(fft(p));
    S=[W(L/2+1:-1:2); W(2:L/2+1)];
    S=real(S); S=(S+flipud(S))/2;
    S=S/sum(S);
    assert(all(isfinite(S)) && abs(sum(S)-1)<1e-9);
end

% LOCAL FUNCTION: Construct the double Dolph-Chebyshev (DDC) kernel.
% A polynomial-based design is evaluated and normalized numerically.
function S=ddc_kernel_paper(L,M,RdB)
    m=L-1; target=10^(RdB/20)/(M-L);
    lo=0; hi=0.1;
    while q_at_x0(hi,m)<target
        hi=2*hi; assert(hi<10,'DDC root not bracketed');
    end
    for it=1:100
        z=(lo+hi)/2;
        if q_at_x0(z,m)<target, lo=z; else, hi=z; end
    end
    z=(lo+hi)/2; x0=cosh(z); alpha=(1+tanh(z))/2;
    t=((0:L-1)'-(L-1)/2)/L;
    s=alpha*chebT_real(m,x0*cos(pi*t))-(1-alpha)*chebT_real(m-2,x0*cos(pi*t));
    k=(-(L-1)/2:(L-1)/2)';
    S=zeros(L,1); block=200;
    for first=1:block:L
        last=min(L,first+block-1);
        S(first:last)=(cos(2*pi*k(first:last)*t')*s)/L;
    end
    S=real(S); S=(S+flipud(S))/2; S=S/sum(S);
end
% LOCAL FUNCTION: Auxiliary scalar expression used in the DDC search.
function q=q_at_x0(z,m)
    a=(1+tanh(z))/2;
    q=a*cosh(m*z)-(1-a)*cosh((m-2)*z);
end
% LOCAL FUNCTION: Evaluate Chebyshev polynomials for real arguments.
function y=chebT_real(m,x)
    y=zeros(size(x)); mid=abs(x)<=1;
    y(mid)=cos(m*acos(x(mid)));
    pos=x>1; y(pos)=cosh(m*acosh(x(pos)));
    neg=x< -1; y(neg)=(-1)^m*cosh(m*acosh(-x(neg)));
end

% LOCAL FUNCTION: Evaluate ideal aperiodic sinc interpolation directly.
% Only nonzero input samples contribute to this finite sinc sum.
function y=direct_aperiodic_sinc(t,sampleTimes,Fs)
    % x[n]=1 only at sampleTimes. Compute the exact finite aperiodic sum.
    % Chunked for bounded memory, with no Signal Processing Toolbox.
    y=zeros(size(t)); chunk=1000;
    for k=1:chunk:numel(t)
        j=k:min(numel(t),k+chunk-1);
        u=bsxfun(@minus, Fs*reshape(t(j),[],1), Fs*reshape(sampleTimes,1,[]));
        z=ones(size(u)); mask=(u~=0);
        z(mask)=sin(pi*u(mask))./(pi*u(mask));
        y(j)=reshape(sum(z,2),size(t(j)));
    end
end
