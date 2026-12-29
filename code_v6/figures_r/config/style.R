# Palette of Figs. 1-5 and S1-S15.
# Blue and orange mark rules, green and purple mark error types. Shape and lightness repeat each contrast.
figure_config=function(palette_id,groups,set_groups){
 stopifnot(palette_id=="idm_ink",all(groups%in%set_groups))
 data.frame(col=c("#164D88","#B24B09","#007469","#853F89","#737D85","#536578"),
 shape=c(16,18,15,17,1,3),line=c(1,2,1,2,3,4),row.names=set_groups)[groups,]
}
set_groups=c("P","C","false","missed","R","D")
style=figure_config("idm_ink",set_groups,set_groups)
ink="#162E3A";mut="#465E69";pale="#D2DFE3";wash="#EFF4F5";accent="#355F71"
# Paired tints in set_groups order
style$light=c("#CBDEF3","#FAD9BF","#92CCC0","#F1DDF2","#E8EBEE","#DBE3EA")
dark=function(k)style[k,"col"]
light=function(k)style[k,"light"]
mut="#536571"
# Auxiliary colors for S5, S6, S13 and S15 only.
auxiliary=c(Swiss="#657F98",influenza="#537D8F",separate="#778DA1")
slateDays=c("#EFF2F5","#ACBDCC","#556D84")
ratioGold=c("#FFF1A9","#D9B52F")
retentionScale=c("#F5F9FC","#B6CFDF","#54758E")
