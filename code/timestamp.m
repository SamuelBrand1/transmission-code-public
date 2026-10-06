classdef timestamp
    %timestamp : a standardised timestamp
    %   Object contains a datetime value, created either
    %   from the current date and time (eg for output with
    %   model evidence), or from a string (eg having read
    %   the timestamp back in from the Posterior* file).


    properties
        value
        string
        format
        tz
    end

    methods
        function obj = timestamp(varargin)
            %timestamp : store a datetime for use as a timestamp
            %   Why? Want to output it as a string for compatability with R,
            %        so want a consistent format, so that will be defined
            %        here.
            %   
            obj.format = 'yyyy-MM-dd HH:mm:ss ZZZZ';
            obj.tz     = 'GMT';
            if nargin == 0 % no arguments, use current time
                obj.value = datetime('Now', 'Format', obj.format, 'TimeZone', obj.tz);
            elseif nargin == 1
                % argument is a string representation of a
                % datetime/timestamp
                if isa(varargin{1}, 'string')
                    obj.value = datetime(varargin{1}, 'Format', obj.format, 'TimeZone', obj.tz);
                % argument is a datetime
                elseif isa(varargin{1}, 'datetime')
                    obj.value = varargin{1};
                else
                    error('timestamp only takes a datetime or a string representation of a datetime as an input')
                end
            end
            obj.string = string(obj.value);
        end

        function outputArg = method1(obj,inputArg)
            %METHOD1 Summary of this method goes here
            %   Detailed explanation goes here
            outputArg = obj.Property1 + inputArg;
        end
    end
end