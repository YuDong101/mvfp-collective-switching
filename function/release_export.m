function release_export(f,name,c)
% Keep panel letters within the R2024b figure export bounds.
tt=findall(f,'Type','text');
for j=1:numel(tt)
 label=tt(j).String;
 if ischar(label) && ~isempty(regexp(label,'^[a-h][1-5]?$','once')) && strcmp(tt(j).Units,'normalized')
  pos=tt(j).Position;
  if pos(2)>1,pos(2)=1.015;tt(j).Position=pos;tt(j).VerticalAlignment='bottom';end
 end
end
drawnow;
% Explicit paper margins preserve text extents on short tiled figures.
f.Units='centimeters';f.InvertHardcopy='off';sz=f.Position;
set(f,'PaperUnits','centimeters','PaperPosition',[.2 .2 sz(3:4)],'PaperSize',sz(3:4)+.4);
print(f,fullfile(c.outputDir,[name '.pdf']),'-dpdf','-painters');
print(f,fullfile(c.outputDir,[name '.png']),'-dpng','-r300');
if c.exportSVG,print(f,fullfile(c.outputDir,[name '.svg']),'-dsvg');end
fprintf('%s exported to %s\n',name,c.outputDir);
end
