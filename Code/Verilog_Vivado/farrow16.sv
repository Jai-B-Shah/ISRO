module farrow16
(
    input  logic                     clk,
    input  logic                     rst,

    input  logic signed [11:0]       din,
    input  logic [15:0]              mu,

    output logic signed [15:0]       dout
);

///////////////////////////////////////////////////////
// Delay Line
///////////////////////////////////////////////////////

logic signed [11:0] x0,x1,x2,x3;

always_ff @(posedge clk)
begin
    if(rst)
    begin
        x0 <= '0;
        x1 <= '0;
        x2 <= '0;
        x3 <= '0;
    end
    else
    begin
        x3 <= x2;
        x2 <= x1;
        x1 <= x0;
        x0 <= din;
    end
end

///////////////////////////////////////////////////////
// Farrow Subfilters
///////////////////////////////////////////////////////

logic signed [15:0] p0;
logic signed [15:0] p1;
logic signed [15:0] p2;
logic signed [15:0] p3;

always_comb
begin

    p0 = (-x3 + 3*x2 - 3*x1 + x0);

    p1 = (3*x3 - 6*x2 + 3*x1);

    p2 = (-3*x3 + 3*x2);

    p3 = x3;

end

///////////////////////////////////////////////////////
// mu powers
///////////////////////////////////////////////////////

logic signed [31:0] mu_q;

logic signed [31:0] mu2;
logic signed [47:0] mu3;

assign mu_q = {16'd0,mu};

assign mu2 = (mu_q * mu_q) >>> 14;
assign mu3 = (mu2  * mu_q) >>> 14;

///////////////////////////////////////////////////////
// Polynomial Evaluation
///////////////////////////////////////////////////////

logic signed [47:0] t1;
logic signed [47:0] t2;
logic signed [47:0] t3;

logic signed [47:0] y;

always_ff @(posedge clk)
begin

    t1 <= p1 * mu_q;
    t2 <= p2 * mu2;
    t3 <= p3 * mu3;

    y  <= (p0 <<< 14)
        + t1
        + t2
        + t3;

end

///////////////////////////////////////////////////////
// Output
///////////////////////////////////////////////////////

always_ff @(posedge clk)
begin
    dout <= y[29:14];
end

endmodule

module farrow_channel
(
    input logic clk,
    input logic rst,

    input logic signed [11:0] adc_in,

    input logic [15:0] mu,

    output logic signed [15:0] delayed_out
);

farrow16 u_farrow
(
    .clk(clk),
    .rst(rst),

    .din(adc_in),

    .mu(mu),

    .dout(delayed_out)
);

endmodule

module steering_bank
(
    input logic clk,
    input logic rst,

    input logic swap_bank,

    input logic wr_en,
    input logic wr_bank,

    input logic [5:0] wr_addr,

    input logic [15:0] wr_data,

    input logic [5:0] rd_addr,

    output logic [15:0] mu_out
);

logic [15:0] bank0 [0:63];
logic [15:0] bank1 [0:63];

logic active_bank;

always_ff @(posedge clk)
begin

    if(rst)
        active_bank <= 1'b0;

    else if(swap_bank)
        active_bank <= ~active_bank;

end

always_ff @(posedge clk)
begin

    if(wr_en)
    begin

        if(wr_bank==0)
            bank0[wr_addr] <= wr_data;
        else
            bank1[wr_addr] <= wr_data;

    end

end

always_comb
begin

    if(active_bank)
        mu_out = bank1[rd_addr];
    else
        mu_out = bank0[rd_addr];

end

endmodule

module adder_tree64
(
    input  logic clk,
    input  logic rst,

    input  logic signed [31:0] din [0:63],

    output logic signed [37:0] dout
);

/////////////////////////////////////////////////
// STAGE 1
/////////////////////////////////////////////////

logic signed [32:0] s1 [0:31];

integer i;

always_ff @(posedge clk)
begin
    if(rst)
    begin
        for(i=0;i<32;i=i+1)
            s1[i] <= '0;
    end
    else
    begin
        for(i=0;i<32;i=i+1)
            s1[i] <= din[2*i] + din[2*i+1];
    end
end

/////////////////////////////////////////////////
// STAGE 2
/////////////////////////////////////////////////

logic signed [33:0] s2 [0:15];

always_ff @(posedge clk)
begin
    if(rst)
    begin
        for(i=0;i<16;i=i+1)
            s2[i] <= '0;
    end
    else
    begin
        for(i=0;i<16;i=i+1)
            s2[i] <= s1[2*i] + s1[2*i+1];
    end
end

/////////////////////////////////////////////////
// STAGE 3
/////////////////////////////////////////////////

logic signed [34:0] s3 [0:7];

always_ff @(posedge clk)
begin
    if(rst)
    begin
        for(i=0;i<8;i=i+1)
            s3[i] <= '0;
    end
    else
    begin
        for(i=0;i<8;i=i+1)
            s3[i] <= s2[2*i] + s2[2*i+1];
    end
end

/////////////////////////////////////////////////
// STAGE 4
/////////////////////////////////////////////////

logic signed [35:0] s4 [0:3];

always_ff @(posedge clk)
begin
    if(rst)
    begin
        for(i=0;i<4;i=i+1)
            s4[i] <= '0;
    end
    else
    begin
        for(i=0;i<4;i=i+1)
            s4[i] <= s3[2*i] + s3[2*i+1];
    end
end

/////////////////////////////////////////////////
// STAGE 5
/////////////////////////////////////////////////

logic signed [36:0] s5 [0:1];

always_ff @(posedge clk)
begin
    if(rst)
    begin
        s5[0] <= '0;
        s5[1] <= '0;
    end
    else
    begin
        s5[0] <= s4[0] + s4[1];
        s5[1] <= s4[2] + s4[3];
    end
end

/////////////////////////////////////////////////
// STAGE 6
/////////////////////////////////////////////////

always_ff @(posedge clk)
begin
    if(rst)
        dout <= '0;
    else
        dout <= s5[0] + s5[1];
end

endmodule

module complex_mult
(
    input logic clk,
    input logic rst,

    input logic signed [15:0] sample,

    input logic signed [15:0] w_real,
    input logic signed [15:0] w_imag,

    output logic signed [31:0] i_out,
    output logic signed [31:0] q_out
);

always_ff @(posedge clk)
begin

    if(rst)
    begin
        i_out <= '0;
        q_out <= '0;
    end
    else
    begin
        i_out <= sample * w_real;
        q_out <= sample * w_imag;
    end

end

endmodule

module beam_accumulator
(
    input logic clk,
    input logic rst,

    input logic signed [15:0] sample [0:63],

    input logic signed [15:0] w_real [0:63],
    input logic signed [15:0] w_imag [0:63],

    output logic signed [37:0] beam_i,
    output logic signed [37:0] beam_q
);

logic signed [31:0] i_mult [0:63];
logic signed [31:0] q_mult [0:63];

genvar k;

generate

for(k=0;k<64;k=k+1)
begin

    complex_mult U_CMULT
    (
        .clk(clk),
        .rst(rst),

        .sample(sample[k]),

        .w_real(w_real[k]),
        .w_imag(w_imag[k]),

        .i_out(i_mult[k]),
        .q_out(q_mult[k])
    );

end

endgenerate

adder_tree64 U_TREE_I
(
    .clk(clk),
    .rst(rst),
    .din(i_mult),
    .dout(beam_i)
);

adder_tree64 U_TREE_Q
(
    .clk(clk),
    .rst(rst),
    .din(q_mult),
    .dout(beam_q)
);

endmodule

module beamformer_top
(
    input logic clk,
    input logic rst,

    //--------------------------------------------------
    // 64 ADC Channels
    //--------------------------------------------------

    input logic signed [11:0] adc_data [0:63],

    //--------------------------------------------------
    // Steering Control
    //--------------------------------------------------

    input logic swap_bank,

    //--------------------------------------------------
    // Beam Outputs
    //--------------------------------------------------

    output logic signed [37:0] beam_i [0:7],
    output logic signed [37:0] beam_q [0:7]
);

/////////////////////////////////////////////////////////
// Delayed Outputs
/////////////////////////////////////////////////////////

logic signed [15:0] delayed_sample [0:63];

/////////////////////////////////////////////////////////
// MU Tables
/////////////////////////////////////////////////////////

logic [15:0] mu_table [0:7][0:63];

/////////////////////////////////////////////////////////
// Weight Tables
/////////////////////////////////////////////////////////

logic signed [15:0] w_real [0:7][0:63];
logic signed [15:0] w_imag [0:7][0:63];

/////////////////////////////////////////////////////////
// FARROW CHANNELS
/////////////////////////////////////////////////////////

genvar ch;

generate

for(ch=0; ch<64; ch=ch+1)
begin : FARROW_BANK

    farrow_channel U_FARROW
    (
        .clk(clk),
        .rst(rst),

        .adc_in(adc_data[ch]),

        //--------------------------------------------------
        // Beam-0 steering delay shown here
        // In final design:
        // select beam-specific μ dynamically
        //--------------------------------------------------

        .mu(mu_table[0][ch]),

        .delayed_out(delayed_sample[ch])
    );

end

endgenerate

/////////////////////////////////////////////////////////
// 8 BEAM ACCUMULATORS
/////////////////////////////////////////////////////////

genvar b;

generate

for(b=0; b<8; b=b+1)
begin : BEAMS

    beam_accumulator U_BEAM
    (
        .clk(clk),
        .rst(rst),

        .sample(delayed_sample),

        .w_real(w_real[b]),
        .w_imag(w_imag[b]),

        .beam_i(beam_i[b]),
        .beam_q(beam_q[b])
    );

end

endgenerate

endmodule

module beamformer_top
(
    input logic clk,
    input logic rst,

    //--------------------------------------------------
    // 64 ADC Channels
    //--------------------------------------------------

    input logic signed [11:0] adc_data [0:63],

    //--------------------------------------------------
    // Steering Control
    //--------------------------------------------------

    input logic swap_bank,

    //--------------------------------------------------
    // Beam Outputs
    //--------------------------------------------------

    output logic signed [37:0] beam_i [0:7],
    output logic signed [37:0] beam_q [0:7]
);

/////////////////////////////////////////////////////////
// Delayed Outputs
/////////////////////////////////////////////////////////

logic signed [15:0] delayed_sample [0:63];

/////////////////////////////////////////////////////////
// MU Tables
/////////////////////////////////////////////////////////

logic [15:0] mu_table [0:7][0:63];

/////////////////////////////////////////////////////////
// Weight Tables
/////////////////////////////////////////////////////////

logic signed [15:0] w_real [0:7][0:63];
logic signed [15:0] w_imag [0:7][0:63];

/////////////////////////////////////////////////////////
// FARROW CHANNELS
/////////////////////////////////////////////////////////

genvar ch;

generate

for(ch=0; ch<64; ch=ch+1)
begin : FARROW_BANK

    farrow_channel U_FARROW
    (
        .clk(clk),
        .rst(rst),

        .adc_in(adc_data[ch]),

        //--------------------------------------------------
        // Beam-0 steering delay shown here
        // In final design:
        // select beam-specific μ dynamically
        //--------------------------------------------------

        .mu(mu_table[0][ch]),

        .delayed_out(delayed_sample[ch])
    );

end

endgenerate

/////////////////////////////////////////////////////////
// 8 BEAM ACCUMULATORS
/////////////////////////////////////////////////////////

genvar b;

generate

for(b=0; b<8; b=b+1)
begin : BEAMS

    beam_accumulator U_BEAM
    (
        .clk(clk),
        .rst(rst),

        .sample(delayed_sample),

        .w_real(w_real[b]),
        .w_imag(w_imag[b]),

        .beam_i(beam_i[b]),
        .beam_q(beam_q[b])
    );

end

endgenerate

endmodule

module delay_controller
(
    input logic clk,
    input logic rst,

    input logic load_mu,

    input logic [2:0] beam_sel,
    input logic [5:0] elem_sel,

    input logic [15:0] mu_in,

    output logic [15:0] mu_table [0:7][0:63]
);

always_ff @(posedge clk)
begin

    if(load_mu)
        mu_table[beam_sel][elem_sel] <= mu_in;

end

endmodule

module beam_scheduler
(
    input logic clk,
    input logic rst,

    input logic update_req,

    output logic swap_bank
);

logic pending;

always_ff @(posedge clk)
begin

    if(rst)
    begin
        pending <= 1'b0;
        swap_bank <= 1'b0;
    end
    else
    begin

        swap_bank <= 1'b0;

        if(update_req)
            pending <= 1'b1;

        if(pending)
        begin
            swap_bank <= 1'b1;
            pending <= 1'b0;
        end

    end
end

endmodule

module beam_output_formatter
(
    input logic clk,

    input logic signed [37:0] beam_i,
    input logic signed [37:0] beam_q,

    output logic [79:0] tdata,
    output logic tvalid
);

always_ff @(posedge clk)
begin

    tdata <= {beam_i,beam_q};
    tvalid <= 1'b1;
end

endmodule

module rfsoc_wrapper
(
    input logic clk300,
    input logic rst,

    input logic signed [11:0] adc_data [0:63],

    output logic [79:0] beam_stream [0:7]
);

logic signed [37:0] beam_i [0:7];
logic signed [37:0] beam_q [0:7];

beamformer_top U_BEAMFORMER
(
    .clk(clk300),
    .rst(rst),

    .adc_data(adc_data),

    .beam_i(beam_i),
    .beam_q(beam_q)
);

genvar b;

generate

for(b=0;b<8;b=b+1)
begin

    beam_output_formatter U_FMT
    (
        .clk(clk300),

        .beam_i(beam_i[b]),
        .beam_q(beam_q[b]),

        .tdata(beam_stream[b]),
        .tvalid()
    );

end

endgenerate

endmodule
