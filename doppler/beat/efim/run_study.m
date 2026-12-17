function run_study(mode)
% Run from extracted study directory. 'full' refreshes included outputs.
if nargin==0,mode='quick';end
if strcmp(mode,'quick')
    check_table_ii();
    return
end
assert(strcmp(mode,'full'),'Use quick or full')
assert(strcmp(pwd,fileparts(mfilename('fullpath'))),'Change to this folder first')
audit_source();paper_check();efim_sweep();rank_check();general_check();
local_test();receiver_check();
compare_init();testinit(500,false);testinit(500,true);
blind_sweep();trial_schedule();mixed_trial();crb_compare();third_grid();lowband();
end
