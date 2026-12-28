 
clear all
clc

dkap0=1;
vkap1=[1.1,1.5,2,3,5];
vx=linspace(dkap0,20);
mcdf=zeros(size(vx,2),size(vkap1,2));
vz=zeros(1,size(vkap1,2));
for i=1:size(vkap1,2)
    mcdf(:,i)=1-(dkap0./vx).^vkap1(1,i);  
    vz(1,i)=dkap0*vkap1(1,i)/(vkap1(1,i)-1);
end

subplot(2,2,1)
plot(vx,mcdf,'LineWidth',1.5)
hold off
legend('\kappa_1=1.10','\kappa_1=1.50','\kappa_1=2.00','\kappa_1=3.00','\kappa_1=5.00', 'Box', 'off', 'FontSize', 11, 'Location', 'southeast') 
xlabel('Value')
ylabel('Cumulative probability')
ylim([0 1])                     
set(gca,'YTick',0:0.2:1)      
ytickformat('%.2f')
xtickformat('%.2f')
set(gca,'XMinorTick', 'on', 'YMinorTick', 'on')
title('(a): Pareto Type I Cumulative Distribution Function (CDF).', 'FontWeight', 'normal')
box off

subplot(2,2,2)
bar(vz)
xticklabels({'\kappa_1=1.10','\kappa_1=1.50','\kappa_1=2.00','\kappa_1=3.00','\kappa_1=5.00'});
ylabel('Value')
ylim([0 12])                     
set(gca,'YTick',0:3:12)      
y_ticks=linspace(0,12,6); 
set(gca,'YTick',y_ticks);
ytickformat('%.2f')
xlabel('Shape')
set(gca,'XMinorTick', 'on', 'YMinorTick', 'on')
title('(b): Unconditional mean of the Pareto Type I distribution.', 'FontWeight', 'normal')
box off

vlam=[1.1,1.5,2,3,5];
mcdf=zeros(length(vx),length(vlam));
vz=zeros(1,length(vlam));

for i=1:length(vlam)
    mcdf(:,i)=1-exp(-vlam(i).*(vx - dkap0));
    vz(1,i)=dkap0+1/vlam(i); 
end
% (c) Thin-Tailed Benchmark CDF (Shifted Exponential)
subplot(2,2,3)
plot(vx,mcdf, 'LineWidth', 1.5)
legend('\lambda=1.10','\lambda=1.50','\lambda=2.00','\lambda=3.00','\lambda=5.00', ...
    'Box', 'off', 'FontSize',11,'Location', 'southeast')
xlabel('Value')
ylabel('Cumulative probability')
ylim([0 1])
set(gca, 'YTick', 0:0.2:1)
ytickformat('%.2f')
xtickformat('%.2f')
set(gca, 'XMinorTick', 'on', 'YMinorTick', 'on')
title('(c): Shifted Exponential Cumulative Distribution Function (CDF).', 'FontWeight', 'normal')
box off

% (d) Thin-Tailed Benchmark Mean
subplot(2,2,4)
bar(vz)
xticklabels({'\lambda=1.10','\lambda=1.50','\lambda=2.00','\lambda=3.00','\lambda=5.00'});
ylabel('Value')
ylim([0 12])
set(gca, 'YTick', linspace(0,12,6))
ytickformat('%.2f')
xlabel('Rate')
set(gca, 'XMinorTick', 'on', 'YMinorTick', 'on')
title('(d): Unconditional mean of the shifted Exponential distribution.', 'FontWeight', 'normal')
box off
