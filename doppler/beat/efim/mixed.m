function c=mixed(c)
% Same start, second pilot at 11 (outer slots) or 9 (inner slots).
% Illustrative long / shorter grant; check resource and scheduling constraints separately.
assert(c.M==8);t=[2 11 16 23 30 37 44 53]'/14000;
c.t=t-mean(t); % Use general_model, not old real time moments.
end
