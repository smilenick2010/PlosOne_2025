clc
clear
load Electric_Field

jxfigure(1.38,0.4)
% jxplot(xx,Sn,'k','LineWidth',1.5);
jxplot(x,Sn,'k','LineWidth',1.5);
% xlim([0,3.0056]);       
% set(gca,'xtick',[0:1:3]);
% ylim([0,1]);
% set(gca,'ytick',[0.0:0.5:1]);
jxlabel('Z-axis (\mum)','Norm.|E_z|^2');
xlim([0,2.9778]);       
set(gca,'xtick',[0:0.5:2.9778]);
ylim([0,1]);                        
set(gca,'ytick',[0:0.5:1]);

% axis off
hold on 

for ii=1:13
    
jxplot(xs(ii)*xs1,ys,'k--');

hold on
end


