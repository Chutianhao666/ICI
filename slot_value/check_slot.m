function check_slot()
% Portable smoke test. The simulation uses independent seeds for each case.
base=tempname;mkdir(base);
alias_check(fullfile(base,'test.csv'));
slot_value(12,base,[23 30 39 44],'test2.csv')
txt=fileread(fullfile(base,'test2.csv'));
assert(numel(strfind(txt,',joint,'))==4 && numel(strfind(txt,',payload,'))==4);
assert(numel(strfind(txt,sprintf('\n')))==49);
delete(fullfile(base,'test.csv'));delete(fullfile(base,'test2.csv'));rmdir(base)
disp('Conditional alias and simulation checks passed');
end
