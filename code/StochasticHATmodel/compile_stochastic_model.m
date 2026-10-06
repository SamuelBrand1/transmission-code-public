function compile_stochastic_model(output_name,override_strategy,override_output,includepaths,libpaths,include_debug_symbols,print_debug,show_warnings,warnings_as_errors,verbose,incremental)
    arguments
        output_name (1,1) string = "StochasticHATmodel";
        override_strategy (1,1) string = "";
        override_output (1,1) string = "";
        includepaths (:,1) string = [
            "/opt/homebrew/include" % For the gsl for people who have it installed through homebrew
        ];
        libpaths (:,1) string = [
            "/opt/homebrew/lib" % For the gsl for people who have it installed through homebrew
        ];
        include_debug_symbols (1,1) logical = 1;
        print_debug (1,1) logical = 0;
        show_warnings (1,1) logical = 1;
        warnings_as_errors (1,1) logical = 0;
        verbose (1,1) int32 = 0; % 1 for verbose. 2 for header debug
        incremental (1,1) logical = 1; % Only for gcc/clang (linux/mac). Speeds up compiling by not recompiling parts that haven't changed
    end

    files = dir(fullfile(".","*.cpp"));
    % files = files(endsWith(string({files.name}),".cpp","IgnoreCase",false));
    filenames = string({files.name});

    if incremental
        try
            success_data = load("incremental_compile_data.mat","LastRunSuccessful");
            if success_data.LastRunSuccessful
                old_incremental_compile_data = load("incremental_compile_data.mat","FileData","OptionData","LastRunSuccessful");
                old_incremental_compile_data.LoadedSuccessfully = 1;

                movefile("incremental_compile_data.mat","incremental_compile_data.mat_old");
                in_progress = struct(LastRunSuccessful = false);
                save("incremental_compile_data.mat",'-struct','in_progress');
            else
                old_incremental_compile_data = struct(LoadedSuccessfully = true, LastRunSuccessful = false);
            end

            disp("Incremental compile data loaded successfully!")
        catch
            disp("Incremental compile data not found.")
            old_incremental_compile_data = struct(LoadedSuccessfully = false, LastRunSuccessful = false);
        end

        [~,compiler_version] = system('g++ -v');

        header_files = dir(fullfile(".","*.hpp"));
        header_filenames = string({header_files.name});

        new_incremental_compile_data.OptionData = struct(...
            override_strategy = override_strategy, ...
            override_output = override_output, ...
            include_debug_symbols = include_debug_symbols, ...
            print_debug = print_debug, ...
            hostname = java.net.InetAddress.getLocalHost().getHostName(), ...
            compiler_version = compiler_version ...
        );
        new_incremental_compile_data.FileData = vertcat(struct2table(files),struct2table(header_files));
        new_incremental_compile_data.FileData = new_incremental_compile_data.FileData(:,["name" "date" "bytes"]);



        if ~old_incremental_compile_data.LoadedSuccessfully
            disp("Incremental compile has been skipped this time because incremental_compile_data.mat was not found. It should be available next compile.")
        elseif ~old_incremental_compile_data.LastRunSuccessful
            disp("Incremental compile has been skipped this time because the last compile attempt failed.")
        elseif old_incremental_compile_data.OptionData.hostname ~= new_incremental_compile_data.OptionData.hostname
            disp("Incremental compile has been skipped this time because incremental_compile_data.mat is not from this computer. It should be available next compile.")
        elseif old_incremental_compile_data.OptionData.compiler_version ~= new_incremental_compile_data.OptionData.compiler_version
            disp("Incremental compile has been skipped this time because the compiler version has changed. It should be available next compile.")
        elseif ~(...
            old_incremental_compile_data.OptionData.override_strategy == new_incremental_compile_data.OptionData.override_strategy &&...
            old_incremental_compile_data.OptionData.override_output == new_incremental_compile_data.OptionData.override_output && ...
            old_incremental_compile_data.OptionData.include_debug_symbols == new_incremental_compile_data.OptionData.include_debug_symbols && ...
            old_incremental_compile_data.OptionData.print_debug == new_incremental_compile_data.OptionData.print_debug ...
        )
            disp("Incremental compile has been skipped this time because compilation options have changed since last compile. It should be available next compile.")
        else
            disp("Using incremental compiling to speed up compilation. If anything goes wrong, retry compiling and incremental compiling will automatically be disabled (or set incremental to 0 to permanently disable).")

            changed_headers = zeros(1,length(header_filenames));

            for i=1:length(header_filenames)
                header = header_filenames(i);
                old_row = strcmp(old_incremental_compile_data.FileData.name,header);
                new_row = strcmp(new_incremental_compile_data.FileData.name,header);
                if old_incremental_compile_data.FileData.bytes(old_row) ~= new_incremental_compile_data.FileData.bytes(new_row)
                    disp(strcat(header," has changed. Recompiling its dependencies"))
                    changed_headers(i) = 1;
                    continue
                end
                if ~strcmp(old_incremental_compile_data.FileData.date{old_row},new_incremental_compile_data.FileData.date{new_row})
                    disp(strcat(header," has a different modified date to the last date remembered. Recompiling its dependencies"))
                    changed_headers(i) = 1;
                    continue
                end
                disp(strcat(header," is unchanged."))
            end

            changed_headers_previous = zeros(1,length(header_filenames));
            while ~all(changed_headers_previous == changed_headers)
                changed_headers_previous = changed_headers;
                for i=1:length(header_filenames)
                    header = header_filenames(i);
                    dependencies = string(regexp(fileread(header),'^#include "(.*\.hpp)"$','tokens','lineanchors','dotexceptnewline'));
                    if any(ismember(header_filenames,dependencies) & changed_headers) && ~changed_headers(i)
                        disp(strcat(header," depends on a header file that has changed. Marking it as modified"))
                        changed_headers(i) = 1;
                    end
                end
            end


            for i = 1:length(filenames)
                filename = filenames(i);
                if filename == "mexFunction.cpp"
                    disp("Compiling mexFunction.cpp")
                    continue
                end
                if ~isfile(replace(filename,".cpp",".o"))
                    disp(strcat(replace(filename,".cpp",".o")," not found. Compiling ",filename))
                    continue
                end
                old_row = strcmp(old_incremental_compile_data.FileData.name,filename);
                new_row = strcmp(new_incremental_compile_data.FileData.name,filename);
                if old_incremental_compile_data.FileData.bytes(old_row) ~= new_incremental_compile_data.FileData.bytes(new_row)
                    disp(strcat(filename," has a different filesize to the last size remembered. Recompiling ",filename))
                    continue
                end
                if ~strcmp(old_incremental_compile_data.FileData.date{old_row},new_incremental_compile_data.FileData.date{new_row})
                    disp(strcat(filename," has a different modified date to the last date remembered. Recompiling ",filename))
                    continue
                end

                dependencies = string(regexp(fileread(filename),'^#include "(.*\.hpp)"$','tokens','lineanchors','dotexceptnewline'));
                changed_dependencies = any(changed_headers & ismember(header_filenames,dependencies));
                if any(changed_dependencies)
                    disp(strcat(filename," depends on a header file that has changed. Marking it as modified"))
                    continue
                end

                disp(strcat("Skipping compiling ",filename))
                filenames(i) = replace(filename,".cpp",".o");
            end
        end
    end

    definitions = {};
    if (strlength(override_strategy)>0)
        definitions = [definitions,{strcat('-DOVERRIDE_STRATEGY_FILE \"',override_strategy,'\"')}];
    end
    if (strlength(override_output)>0)
        definitions = [definitions,{strcat('-DOVERRIDE_OUTPUT_FILE \"',override_output,'\"')}];
    end
    if (print_debug)
        definitions = [definitions,{strcat('-DDEBUG_PRINT')}];
    end

    options = {};
    for i = 1:length(includepaths)
        includepath = includepaths(i);
        if (strlength(includepath)>0)
            options = [options,{strcat('-I"',includepath,'"')}];
        end
    end
    for i = 1:length(libpaths)
        libpath = libpaths(i);
        if (strlength(libpath)>0)
            options = [options,{strcat('-L"',libpath,'"')}];
        end
    end
    if (include_debug_symbols)
        options = [options,{"-g"}];
    end
    if (verbose)
        options = [options,{"-v"}];
    end

    compiler_flags = struct();

    compiler_flags.std = "c++20";

    msvc_compiler_flags = struct();
    gcc_clang_compiler_flags = struct();

    if (~include_debug_symbols)
        gcc_clang_compiler_flags.O3 = ""; % Optimisation level 3. Might interfere with debugging
        msvc_compiler_flags.O2 = ""; % Optimise for speed
    else
        gcc_clang_compiler_flags.Og = ""; % Debug level optimisation
        msvc_compiler_flags.Od = ""; % Disable optimisation
    end

    linker_flags = {};

    % Use '__' instead of '-' because matlab structs can't contain hyphens
    if (warnings_as_errors)
        compiler_flags.Werror = "";
    end
    if (show_warnings)
        compiler_flags.Wall = ""; % On MSVC, you might want to change this to W4
        compiler_flags.Wextra = "";
        compiler_flags.Wconversion = "";
        compiler_flags.Wpedantic = "";
        compiler_flags.Wno__sign__conversion = "";
        compiler_flags.Wno__unused__parameter = "";
        % Include the matlab header files as "system headers" (gcc etc.) or
        % "external" so they don't raise annoying warnings we can't do
        % anything about.
        compiler_flags_suffix_gcc_clang = string(' -isystem "$MATLABROOT/extern/include"');
        compiler_flags_suffix_msvc = string(' /experimental:external /external:anglebrackets /external:W0 /external:templates-');

        % Turn on checks for undefined behaviour and memory leaks etc.
        % (this adds runtime checks so we'll only include it in debug
        % builds)
        % if (include_debug_symbols)
        %     compiler_flags_suffix_gcc_clang = strcat(compiler_flags_suffix_gcc_clang," -fsanitize=address"); % -fsantize=leak -fsanitize=pointer-compare -fsanitize=pointer-subtract -fsanitize=undefined
        %     linker_flags = {
        %         'LDFLAGS="$LDFLAGS -shared-libsan -static-libstdc++"'
        %     };
        %     compiler_flags_suffic_msvc = strcat(compiler_flags_suffic_msvc,' /sdl');
        % end
    else
        compiler_flags_suffix_gcc_clang = "";
        compiler_flags_suffix_msvc = "";
    end

    if mod(idivide(verbose,2^1),2)
        compiler_flags_suffix_gcc_clang = strcat(compiler_flags_suffix_gcc_clang," -H");
    end

    flags = {
        strcat('COMPFLAGS="$COMPFLAGS'," ",stringify_flag_struct(compiler_flags,"/",":"," ")," ",stringify_flag_struct(msvc_compiler_flags,"/",":"," "),compiler_flags_suffix_msvc,'"') % For VS on Windows
        strcat('CXXFLAGS="$CXXFLAGS'," ",stringify_flag_struct(compiler_flags,"-","="," ")," ",stringify_flag_struct(gcc_clang_compiler_flags,"-","="," "),compiler_flags_suffix_gcc_clang,'"') % For literally every other compiler
    };


    clear mex;

    mex(filenames{:},definitions{:},options{:},flags{:},'-lgsl','-lgslcblas',linker_flags{:},'-output',output_name);

    % This will only be written if mex successfully ran, so we can be sure
    % we're not leaving duff information
    if incremental
        new_incremental_compile_data.CompilationDate = datetime;
        new_incremental_compile_data.LastRunSuccessful = true;
        save("incremental_compile_data.mat",'-struct',"new_incremental_compile_data")
        disp("Incremental compile data saved.")
    end

    output_files = string({dir(output_name+".mex*").name});

    for file = output_files
        copyfile(file,"..")
    end
end

function out_string = stringify_flag_struct(struct,flag_char,equal_char,flag_separator_char)
    out_string = "";
    flags = fieldnames(struct);
    for i = 1:numel(flags)
        out_string = strcat(out_string,flag_char,replace(flags{i},"__","-"));
        value = struct.(flags{i});
        if value ~= ""
            out_string = strcat(out_string,equal_char,value);
        end
        if i ~= numel(flags)
            out_string = strcat(out_string,flag_separator_char);
        end
    end
end
