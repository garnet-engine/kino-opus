require "kino-ogg"

module Kino::Opus
  SAMPLE_RATE = 48_000

  class Error < Exception
  end

  record Decoded, samples : Slice(Float32), sample_rate : Int32, channels : Int32 do
    def frames : Int32
      @channels > 0 ? @samples.size // @channels : 0
    end
  end
end

require "./kino-opus/ogg_headers"
require "./kino-opus/packet"
require "./kino-opus/range_coder"
require "./kino-opus/celt_tables"
require "./kino-opus/celt_mdct"
require "./kino-opus/celt_pvq"
require "./kino-opus/celt_decoder"
require "./kino-opus/celt_encoder"
require "./kino-opus/silk_tables"
require "./kino-opus/silk_decoder"
require "./kino-opus/decoder"
require "./kino-opus/encoder"
