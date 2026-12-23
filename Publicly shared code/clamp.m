%辅助函数:数值截断（防止acos输入超出[-1,1]）
function val=clamp(val,min_val,max_val)
val=max(val, min_val);
val=min(val, max_val);
end